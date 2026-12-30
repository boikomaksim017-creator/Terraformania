"""Check the headless boundary, local includes and scientific input data."""
from pathlib import Path
import hashlib
import re

root = Path(__file__).resolve().parents[1]
src = root / 'src'
inputs = [
    ('mola.bin', 1440*720*2, '42d4fc6eb51b294b0355c5e5a6eb90c3015e26ce2a7d103e4681f69eab32e2e2'),
    ('polar.bin', 2*360*84*2, '065f3cafbac89a302e4bb0a9f70cfcab6968141b03f7f105e79e488c8b06437b'),
    ('inertia.bin', 1440*720*2, 'e8321f229b33dd953deb1db0384fc3650e5a57e17f6f6e1c772d419dbed71253'),
    ('spectra.bin', 224640, '54aa0f0508e484b567c01fca22f17f1796ec568a18d2145c34324f3f52efc7ef'),
]
for name, size, digest in inputs:
    data = (src / name).read_bytes()
    if len(data) != size or hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f'Unexpected scientific input {name}')

edges = {}
for path in src.rglob('*'):
    if path.suffix not in ('.hpp', '.cpp'):
        continue
    local = path.relative_to(src)
    module = local.parts[0]
    edges[path] = []
    for kind, name in re.findall(r'^\s*#\s*include\s*([<"])([^">]+)', path.read_text(encoding='utf-8'), re.M):
        if module in ('sim', 'runtime') and re.match('windows|d3d|dxgi|wrl/|winuser|wingdi|filesystem', name, re.I):
            raise ValueError(f'Forbidden dependency {local} -> {name}')
        if kind != '"':
            continue
        target = (path.parent / name).resolve(strict=True)
        layer = target.relative_to(src).parts[0]
        if (module == 'sim' and layer != 'sim') or (module == 'runtime' and layer not in ('runtime', 'sim')):
            raise ValueError(f'Layer violation {local} -> {name}')
        edges[path].append(target)

done = set()
def visit(path, stack):
    if path in stack:
        raise ValueError(f'Include cycle at {path}')
    if path not in done:
        for dep in edges.get(path, ()):
            visit(dep, stack + [path])
        done.add(path)

for path in edges:
    visit(path, [])
for name in re.findall(r'RCDATA\s+"([^"]+)"', (src / 'mars.rc').read_text(encoding='utf-8')):
    (src / name).resolve(strict=True)
print(f'{len(edges)} C++ files, {sum(map(len, edges.values()))} local includes, four datasets checked')
