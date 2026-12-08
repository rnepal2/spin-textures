"""Pack final data, versions, source, figures and methodological caveats."""
import json,platform,hashlib
from pathlib import Path
import zipfile
import numpy,scipy,matplotlib
D=Path(__file__).resolve().parent
files=[
    *D.glob('*.py'),D/'resume.sh',D/'SCOPE.md',D/'RESULTS.md',D/'summary.json',
    D/'one_dim_guarded.json',D/'dealias-SkX25.json',D/'dealias-SkX25.npz',
    *(D/'runs').glob('*.json'),
    *(D/'runs').glob('refine_1.40_square_from_hex*.npz'),
    *(D/'runs').glob('square_x2_fine*.npz'),
    D/'runs'/'square_x2_polished.npz',
    *(D/'dark').glob('*.png'),*(D/'dark').glob('*.svg'),
    *(D/'light').glob('*.png'),*(D/'light').glob('*.svg'),
]
dep={'python':platform.python_version(),'numpy':numpy.__version__,'scipy':scipy.__version__,
     'matplotlib':matplotlib.__version__,'upstream_source':'ee2cce26a1e54852da9da67b4c20f72d155cbe88'}
(D/'versions.json').write_text(json.dumps(dep,indent=2)); files.append(D/'versions.json')
files=sorted(set(files)); pack=D/'Rashba-Fig5-equilibrium-repro.zip'
with zipfile.ZipFile(pack,'w',zipfile.ZIP_DEFLATED) as z:
    for f in files: z.write(f,f.relative_to(D).as_posix())
    z.writestr('SHA256SUMS',''.join(f'{hashlib.sha256(f.read_bytes()).hexdigest()}  {f.relative_to(D)}\n' for f in files))
with zipfile.ZipFile(pack) as z:
    assert z.testzip() is None
    for f in files: assert z.read(f.relative_to(D).as_posix())==f.read_bytes()
print(pack,pack.stat().st_size,hashlib.sha256(pack.read_bytes()).hexdigest(),len(files)+1)
