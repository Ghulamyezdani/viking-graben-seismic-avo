"""Download Mobil AVO Viking Graben Line 12 and verify it. Fallback copy:
https://zenodo.org/records/23481108 (place the files in 02_Original_Dataset by hand)."""
import hashlib, os, tarfile, urllib.request
D = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "02_Original_Dataset")
URL = "https://s3.amazonaws.com/open.source.geoscience/open_data/Mobil_Avo_Viking_Graben_Line_12/"
for line in open(os.path.join(D, "SHA256SUMS.txt")):
    want, name = line.split(); path = os.path.join(D, name)
    if not os.path.exists(path):
        print("downloading", name); urllib.request.urlretrieve(URL + name, path)
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""): h.update(b)
    print(name, "OK" if h.hexdigest() == want else "CHECKSUM DIFFERS")
os.makedirs(os.path.join(D, "wells"), exist_ok=True)
with tarfile.open(os.path.join(D, "mobil_wellogs.tar.gz")) as t: t.extractall(os.path.join(D, "wells"), filter="data")
