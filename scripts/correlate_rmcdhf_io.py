"""Correlate rank-labelled D events with adjacent /proc samples in a diagnostic result."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
import re
from typing import Any


def require(ok: bool, message: str) -> None:
    if not ok:
        raise ValueError(message)


def events_by_offset(path: Path, report: dict) -> dict[int, list[dict]]:
    events = defaultdict(list)
    ranks = Counter()
    if path.exists() or report["D_thread_observations"]:
        with path.open() as stream:
            for line in stream:
                event = json.loads(line)
                events[event["raw_offset"]].append(event)
                ranks[str(event["rank"])] += 1
    expected = Counter({r: data["states"].get("D", 0) for r, data in report["rank_evidence"].items()})
    require(ranks == expected and sum(ranks.values()) == report["D_thread_observations"]
            and len(events) == report["samples_with_solver_D"], f"{path}: event totals differ from report")
    return events


def proc_read(io: dict) -> int | None:
    match = re.search(r"^read_bytes:\s*(\d+)$", io.get("text", ""), re.M)
    return int(match[1]) if match else None


def system_counts(system: dict, device: str | None) -> dict:
    counts = {}
    if device:
        for line in system["diskstats"].get("text", "").splitlines():
            f = line.split()
            if len(f) >= 14 and ":".join(f[:2]) == device:
                counts.update(device_read_bytes=512*int(f[5]), device_write_bytes=512*int(f[9]),
                              queued_ms=int(f[13]), in_flight=int(f[11]), device_name=f[2])
                break
    for scope, total in re.findall(r"^(some|full)\s+.*?\btotal=(\d+)$",
                                   system["pressure/io"].get("text", ""), re.M):
        counts[f"host_io_{scope}_us"] = int(total)
    return counts


def difference(first: int | None, last: int | None) -> int | None:
    return last - first if first is not None and last is not None and last >= first else None


def correlate(folder: Path, report: dict, rank_count: int, device: str | None) -> dict:
    events = events_by_offset(folder / "D-events.jsonl", report)
    rows = [e for batch in events.values() for e in batch]
    result: dict[str, Any] = {
        "D_snapshots": len(events), "D_thread_observations": len(rows),
        "distinct_D_ranks": len({e["rank"] for e in rows}),
        "peak_D_ranks_per_snapshot": max((len({e["rank"] for e in b}) for b in events.values()), default=0),
        "phases": dict(Counter(e["phase"] for e in rows)), "wchan": dict(Counter(e["wchan"] for e in rows))}
    raw = folder / "samples/samples.jsonl"
    if not raw.exists():
        return dict(result, status="events_only", missing="samples/samples.jsonl")
    roots = json.loads((raw.parent / "metadata.json").read_text())["root_identities"]
    require(len(roots) == rank_count and raw.stat().st_size == report["bytes"], f"{raw}: size or root count mismatch")
    all_ranks = set(range(rank_count))
    windows = []
    groups: dict[str, dict] = {key: {"intervals": 0, "metrics": {}} for key in ("with_D", "without_observed_D")}
    old_time, old_reads, old_system = None, {}, {}
    samples = 0
    with raw.open("rb") as stream:
        while True:
            offset = stream.tell()
            line = stream.readline()
            if not line:
                break
            s = json.loads(line)
            batch = events.pop(offset, [])
            samples += 1
            reads, raw_d = {}, set()
            for proc in s["processes"]:
                pid = proc["pid"]
                if roots.get(str(pid)) != proc["starttime_ticks"]:
                    continue
                raw_d.update((pid, t["pid"]) for t in proc["tasks"] if t["state"] == "D")
                rank = proc["environment"].get("rank")
                if rank is not None:
                    rank = int(rank)
                    require(rank in all_ranks and rank not in reads, f"{raw}:{offset}: rank conflict")
                    reads[rank] = (pid, proc_read(proc["io"]))
            require(raw_d == {(e["pid"], e["tid"]) for e in batch} and len(raw_d) == len(batch)
                    and all(e["utc"] == s["utc"] and
                            (e["rank"] not in reads or e["pid"] == reads[e["rank"]][0]) for e in batch),
                    f"{raw}:{offset}: event timestamp or thread identity mismatch")
            sys_counts = system_counts(s["system"], device)
            tick = s["start_ns"]
            if old_time is not None:
                seconds = (tick - old_time) / 1e9
                require(seconds > 0, f"{raw}:{offset}: non-increasing sample clock")
                deltas = {rank: difference(old_reads[rank][1], value[1]) for rank, value in reads.items()
                          if rank in old_reads and value[0] == old_reads[rank][0]}
                d_ranks = {e["rank"] for e in batch}
                complete = deltas.keys() == all_ranks
                metrics = {k: difference(old_system.get(k), sys_counts.get(k))
                           for k in ("device_read_bytes", "device_write_bytes", "queued_ms", "host_io_some_us", "host_io_full_us")}
                if sys_counts.get("device_name") != old_system.get("device_name"):
                    for k in ("device_read_bytes", "device_write_bytes", "queued_ms"):
                        metrics[k] = None
                metrics["rank_read_bytes"] = sum(deltas.values()) if complete and None not in deltas.values() else None
                if complete:
                    group = groups["with_D" if batch else "without_observed_D"]
                    group["intervals"] += 1
                    for key, value in metrics.items():
                        if value is not None:
                            item = group["metrics"].setdefault(key, {"total": 0, "seconds": 0., "intervals": 0})
                            item["total"] += value
                            item["seconds"] += seconds
                            item["intervals"] += 1
                if batch:
                    windows.append(dict(metrics, utc=s["utc"], raw_offset=offset, interval_seconds=seconds,
                                        D_ranks=sorted(d_ranks), phases=dict(Counter(e["phase"] for e in batch)),
                                        D_rank_read_bytes=sum(deltas[r] for r in d_ranks)
                                        if all(deltas.get(r) is not None for r in d_ranks) else None,
                                        device_in_flight=sys_counts.get("in_flight"), all_ranks_mapped=complete))
            elif batch:
                windows.append({"raw_offset": offset, "utc": s["utc"], "reason": "no previous snapshot"})
            old_time, old_reads, old_system = tick, reads, sys_counts
    require(not events and samples == report["samples"], f"{raw}: snapshot count or offsets differ from report")
    for group in groups.values():
        for key, item in group["metrics"].items():
            rate = item["total"] / item["seconds"]
            if key == "queued_ms":
                item["mean_queue_depth"] = rate / 1000
            elif key.endswith("_us"):
                item["stall_percent"] = rate / 10000
            else:
                item["bytes_per_second"] = rate
    return dict(result, status="correlated", groups=groups, D_windows=windows)


def analyze(directory: Path, device: str | None) -> dict:
    report = json.loads((directory / "report.json").read_text())
    device = device or report.get("mcp_device")
    trials = {name: correlate(directory / name, run["sampling"], report["ranks"], device)
              for name, run in report["trials"].items() if "sampling" in run}
    require(bool(trials), "Report has no completed external sampling trial")
    return {"job": report["job"], "ranks": report["ranks"], "device_major_minor": device, "trials": trials}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="diagnostic result directory containing report.json")
    parser.add_argument("--device", help="numeric major:minor of the spin-angular coefficient filesystem at sampling time")
    args = parser.parse_args()
    if args.device and not re.fullmatch(r"\d+:\d+", args.device):
        parser.error("--device requires numeric major:minor")
    try:
        print(json.dumps(analyze(args.directory, args.device), indent=2, allow_nan=False))
    except (OSError, KeyError, ValueError, TypeError) as exc:
        parser.exit(1, f"error: {exc}\n")
