"""Rebuild the reduced, offline Mars datasets. No raw lines shipped."""
import hashlib
import io
from pathlib import Path
import re
import subprocess
import zipfile
import numpy as np

cache = Path("build/thermal")
out = cache / "output"
out.mkdir(exist_ok=True, parents=True)
par = "https://raw.githubusercontent.com/nzhagen/hitran/e627718024112c9a96c1cbc98fcbe3d44a046b33/par/"
pds = "https://pds-geosciences.wustl.edu/mgs/mgs-m-tes-5-timap-v1/mgst_9001/data/"
cia = "https://hitran.org/data/CIA/main/"
pairs = ["CO2-H2_2024", "CO2-CH4_2024", "CO2-CO2_2024", "CO2-Ar_2021", "N2-N2_2021", "N2-H2_2024"]
species = [(2,44.0095,1), (1,18.0153,1.5), (5,28.0101,1), (6,16.043,1.5),
           (11,17.031,1.5), (3,47.998,1.5), (9,64.066,1.5), (7,31.9988,1)]
sources = []

def fetch(url):
    path = cache / url.split("/")[-1]
    if not path.exists():
        print(url)
        tmp = path.with_suffix(".tmp")
        subprocess.run(["curl", "-fsSL", "--proto", "=https", "--retry", "2",
                        "--max-time", "90", "-o", str(tmp), url], check=True)
        tmp.replace(path)
    data = path.read_bytes()
    sources.append(hashlib.sha256(data).hexdigest()+"  "+url)
    return data

def terrain():
    raw = fetch(pds+"global_ti_night_2007.img")
    v = np.frombuffer(raw, ">i2").reshape(3600,7200)
    # PDS 20 px/degree, west edge -180; same registration as MOLA at 4 px/degree.
    assert v.min() >= 0 and v.max() <= 5000
    v = np.rint(v.reshape(720,5,1440,5).mean((1,3)))
    v = np.roll(v,720,axis=1)
    print("TES", v.min(),np.median(v),v.max())
    v.astype("<u2").tofile(out/"inertia.bin")

def lines(number):
    stem = f"{number:02}_hit12"
    for suffix in [".par", ".par.zip", ".zip"]:
        try:
            data = fetch(par+stem+suffix)
        except subprocess.CalledProcessError:
            continue
        if data[:2] == b"PK":
            archive = zipfile.ZipFile(io.BytesIO(data))
            data = archive.read(next(n for n in archive.namelist() if n.lower().endswith(".par")))
        assert int(data[:2]) == number
        print("Lines", number, len(data.splitlines()))
        return data
    raise ValueError(stem)

def collision(name):
    data = fetch(cia+name+".cia")
    print(name, len(data), data[:70])
    return data

if __name__ == "__main__":
    for job in [terrain, *[lambda n=n: collision(n) for n in pairs], *[lambda n=n: lines(n) for n,_,_ in species]]:
        try:
            job()
        except Exception as error:
            print("Source error",repr(error))
    (out/"sources.sha256").write_text("\n".join(sources)+"\n")
    assert len(sources) == 1+len(pairs)+len(species)
