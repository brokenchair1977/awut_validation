"""Download the public SPARC rotation-curve archive, check its SHA-256 and unpack it into code/data/sparc/.
The data belong to the SPARC authors (Lelli, McGaugh & Schombert 2016) and are not redistributed here."""
import hashlib, io, os, sys, urllib.request, zipfile
URL = 'https://astroweb.case.edu/SPARC/Rotmod_LTG.zip'
SHA = '0a80cc90714828cc28b7dd57923576714d209f2490328c087c4a4ad607faf588'
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'sparc')

if __name__ == '__main__':
    raw = urllib.request.urlopen(URL, timeout=60).read(); h = hashlib.sha256(raw).hexdigest()
    if h != SHA: sys.exit(f'SHA-256 mismatch: expected {SHA}, got {h}. The published archive has changed; results would not be comparable.')
    os.makedirs(OUT, exist_ok=True); k = 0
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        for m in z.namelist():
            b = os.path.basename(m)
            if b.endswith('_rotmod.dat') and b == m.split('/')[-1]:
                open(os.path.join(OUT, b), 'wb').write(z.read(m)); k += 1
    print(k, 'rotation-curve files in', OUT)
