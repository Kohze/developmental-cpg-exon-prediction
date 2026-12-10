from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import pandas as pd
import requests

OUT = Path(__file__).resolve().parent
BASE = "https://recount-opendata.s3.amazonaws.com/recount3/release/mouse/data_sources/sra/"

def fetch(ext):
    part = ("metadata/06/SRP110806/sra.sra.SRP110806.MD.gz" if ext == "MD" else
            f"junctions/06/SRP110806/sra.junctions.SRP110806.ALL.{ext}.gz")
    target = OUT / "raw" / (ext + ".gz")
    if not target.exists():
        tmp = target.with_suffix(".partial")
        with requests.get(BASE + part, stream=True, timeout=100) as response:
            response.raise_for_status()
            with tmp.open("wb") as stream:
                for block in response.iter_content(2**20):
                    stream.write(block)
            assert tmp.stat().st_size == int(response.headers["Content-Length"])
        tmp.replace(target)
    with target.open("rb") as stream:
        return ext, BASE + part, target.stat().st_size, hashlib.file_digest(stream, "sha256").hexdigest()

if __name__ == "__main__":
    (OUT/"raw").mkdir(exist_ok=True)
    with ThreadPoolExecutor(4) as pool:
        pd.DataFrame(pool.map(fetch, ["ID","MD","RR","MM"]), columns=["kind","url","bytes","sha256"]).to_csv(
            OUT / "fetal_inputs.tsv", sep="\t", index=False)
