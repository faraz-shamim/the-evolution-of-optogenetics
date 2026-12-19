"""Verify that the frozen protocol is unchanged. python -I tools/check_frozen.py (run from the package root)."""
import hashlib, sys, os
root = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
exp = open(os.path.join(root, "protocol", "PROTOCOL_HASH.txt"), encoding="utf-8").read().split()[0]
got = hashlib.sha256(open(os.path.join(root, "protocol", "PROTOCOL_v1.md"), "rb").read()).hexdigest()
print("expected", exp); print("found   ", got); print("OK" if exp == got else "MISMATCH"); sys.exit(0 if exp == got else 1)
