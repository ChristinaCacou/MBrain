"""Download the pinned public IBL table; verify its Git blob SHA before writing."""
from pathlib import Path
from urllib.request import urlopen
import hashlib

URL = "https://raw.githubusercontent.com/int-brain-lab/paper-brain-wide-map/118fc36cb3602934466ad2c6087c2b3b441f9f1f/brainwidemap/meta/region_info.csv"
EXPECTED = "cfe0bde94843a03bccf4e3a4bc31903fa62c75a1"
with urlopen(URL, timeout=60) as response:
    data = response.read()
actual = hashlib.sha1(("blob " + str(len(data)) + "\0").encode() + data).hexdigest()
if actual != EXPECTED:
    raise RuntimeError(f"Upstream Git blob mismatch: {actual} != {EXPECTED}")
path = Path(__file__).resolve().parent / "region_info.csv"
path.write_bytes(data)
print(f"Verified {actual}; saved {path.name}")
