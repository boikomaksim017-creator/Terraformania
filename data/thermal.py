"""Rebuild the reduced, offline Mars datasets. No raw lines shipped."""
import hashlib
import io
from pathlib import Path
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
locked = {url: digest for digest, url in (line.split() for line in
          Path("data/thermal.sha256").read_text().splitlines())}

def fetch(url):
    path = cache / url.split("/")[-1]
    if not path.exists():
        print(url)
        tmp = path.with_suffix(".tmp")
        subprocess.run(["curl", "-fsSL", "--proto", "=https", "--retry", "2",
                        "--max-time", "90", "-o", str(tmp), url], check=True)
        tmp.replace(path)
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != locked[url]:
        raise ValueError(f"source digest mismatch: {url}")
    return data

def terrain():
    raw = fetch(pds+"global_ti_night_2007.img")
    v = np.frombuffer(raw, ">i2").reshape(3600,7200)
    # PDS 20 px/degree, west edge -180; same registration as MOLA at 4 px/degree.
    assert v.min() >= 0 and v.max() <= 5000
    block = v.reshape(720,5,1440,5)
    v = np.rint(block.sum((1,3))/np.maximum(1,(block>0).sum((1,3))))
    v = np.roll(v,720,axis=1)
    print("TES", v.min(),np.median(v),v.max())
    v.astype("<u2").tofile(out/"inertia.bin")

bands = np.array([0,250,450,550,620,690,760,900,1100,1250,1450,1800,2500])
temperatures = [120,170,220,270,330,420]
quantiles = np.array([0,.05,.15,.25,.35,.45,.55,.65,.75,.83,.9,.95,.98,.995,.999,.9999,1])

def lines(number, mass, power):
    url = next(u for u in locked if u.startswith(par+f"{number:02}_hit12."))
    data = fetch(url)
    if data[:2] == b"PK":
        archive = zipfile.ZipFile(io.BytesIO(data))
        data = archive.read(next(n for n in archive.namelist() if n.lower().endswith(".par")))
    assert int(data[:2]) == number
    with (cache/"lines").open("w") as f:
        print(mass*.001, power, file=f)
        count = 0
        for line in data.splitlines():
            nu = float(line[3:15])
            if not 0 < nu < 2525:
                continue
            strength = float(line[15:25])
            energy = float(line[45:55])
            if strength < 1e-29 or energy < 0:
                continue
            width = float(line[40:45]) if number == 2 else float(line[35:40])
            if width <= 0:
                width = float(line[35:40])
            if width > 0:
                print(nu,strength,energy,width,float(line[55:59]),file=f)
                count += 1
    print("Line list",number,count)
    with (cache/"lines").open() as f, (cache/"cross").open("wb") as target:
        subprocess.run([cache/"spectrum"],stdin=f,stdout=target,check=True)
    spec = np.memmap(cache/"cross",dtype="float64",mode="r",shape=(6,6,1250000))
    k = []
    for lo,hi in zip(bands,bands[1:]):
        x = np.sort(spec[:,:,lo*500:hi*500],axis=-1)
        # Sorted interval means. Convert cm² per molecule to m² per kg.
        a = np.rint(quantiles*x.shape[-1]).astype(int)
        k.append(np.add.reduceat(x,a[:-1],axis=2)/np.diff(a)*6.02214076e22/mass)
    return np.stack(k,axis=2)

def collision(name):
    raw = iter(fetch(cia+name+".cia").splitlines())
    groups = {}
    for header in raw:
        if not header.strip():
            continue
        lo,hi,count,temp = [float(header[a:b]) for a,b in [(20,30),(30,40),(40,47),(47,54)]]
        xy = np.loadtxt([next(raw) for _ in range(int(count))],usecols=(0,1),ndmin=2)
        assert xy.shape == (count,2)
        # Multiple spectra with slightly different coverage for the same
        # vibrational band are alternatives, not additive contributions.
        band = next((span for span in groups if min(hi,span[1])-max(lo,span[0])
                     > .5*min(hi-lo,span[1]-span[0])),(lo,hi))
        groups.setdefault(band,[]).append((temp,xy))
    print("Collision",name,[(g,len(d)) for g,d in groups.items()])
    # Integrate each tabulated interval separately, cm^5 molecule^-2 to m^5.
    coeff = np.zeros((len(temperatures),len(bands)-1))
    for group in groups.values():
        group.sort(key=lambda v:v[0])
        temps = np.unique([t for t,_ in group])
        for i,(l,r) in enumerate(zip(bands,bands[1:])):
            values = []
            for t,xy in group:
                x,y = xy.T
                pts = np.r_[l,x[(x>l)&(x<r)],r]
                values.append(np.trapezoid(np.interp(pts,x,np.maximum(y,0),left=0,right=0),pts)/(r-l))
            avg = [np.mean([z for (t,_),z in zip(group,values) if t==tt]) for tt in temps]
            coeff[:,i] += np.interp(temperatures,temps,avg)*1e-10
    return coeff

if __name__ == "__main__":
    terrain()
    subprocess.run(["g++","-O3","-std=c++17","data/spectrum.cpp","-o",cache/"spectrum"],check=True)
    coll = np.array([collision(n) for n in pairs])
    k = np.array([lines(*s) for s in species])
    assert np.isfinite(k).all() and (k>=0).all() and np.all(k.max((1,2,3,4))>0)
    assert np.isfinite(coll).all() and (coll>=0).all() and np.all(coll.max((1,2))>0)
    with (out/"spectra.bin").open("wb") as f:
        k.astype("<f4").tofile(f)
        coll.astype("<f8").tofile(f)
    for name in sorted(out.glob("*.bin")):
        print(hashlib.sha256(name.read_bytes()).hexdigest(), name)
