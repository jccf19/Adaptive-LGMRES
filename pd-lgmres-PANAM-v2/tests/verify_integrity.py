"""Verify the original solver and data bytes using the archived SHA-256 hashes."""
from pathlib import Path
import hashlib
import json
root = Path(__file__).resolve().parents[1]
manifest = json.loads((root / 'tests/original_sha256.json').read_text())
failed = []
for relative, expected in manifest.items():
    path = root / relative
    if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        failed.append(relative)
if failed:
    raise SystemExit('FAIL: ' + ', '.join(failed))
print(f'PASS: {len(manifest)} files match the original bytes.')
