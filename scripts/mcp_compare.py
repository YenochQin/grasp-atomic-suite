#!/usr/bin/env python3
"""Compatibility entry point for spin_angular_compare."""
from spin_angular_compare import *  # Keep the former Python interface available.
from spin_angular_compare import SpinAngularError as MCPError, main

if __name__ == "__main__":
    raise SystemExit(main())
