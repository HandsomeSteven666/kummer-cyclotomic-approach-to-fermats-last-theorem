"""Archive primary HTML sources with URL, retrieval time, and SHA-256."""
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from hashlib import sha256
from pathlib import Path
from urllib.request import Request, urlopen
import json

SOURCES = {
    "2108.08572_abs": "https://arxiv.org/abs/2108.08572",
    "2108.08572v4": "https://arxiv.org/html/2108.08572v4",
    "2602.05090_abs": "https://arxiv.org/abs/2602.05090",
    "2602.05090v1": "https://arxiv.org/html/2602.05090v1",
    "2410.01466_abs": "https://arxiv.org/abs/2410.01466",
    "2410.01466v3": "https://arxiv.org/html/2410.01466v3",
}


def retrieve(item):
    name, url = item
    folder = Path(__file__).resolve().parent / "sources"
    folder.mkdir(exist_ok=True)
    now = datetime.now(timezone.utc).isoformat()
    try:
        with urlopen(Request(url, headers={"User-Agent": "Independent-Math-Research/1.0"}),
                     timeout=25) as response:
            data = response.read()
            content_type = response.headers.get("Content-Type", "")
            resolved_url = response.url
        if "html" not in content_type.lower():
            raise ValueError("Unexpected content type: " + content_type)
        target = folder / (name + ".html")
        target.write_bytes(data)
        return {"id": name, "url": url, "resolved_url": resolved_url,
                "retrieved_utc": now, "bytes": len(data),
                "sha256": sha256(data).hexdigest(), "path": str(target), "status": "saved"}
    except Exception as error:
        return {"id": name, "url": url, "retrieved_utc": now,
                "status": "failed", "error": str(error)}


if __name__ == "__main__":
    with ThreadPoolExecutor(max_workers=3) as pool:
        rows = list(pool.map(retrieve, SOURCES.items()))
    target = Path(__file__).resolve().parent / "source_snapshots.json"
    target.write_text(json.dumps(rows, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    for row in rows:
        print(row["id"], row["status"], row.get("bytes", ""), row.get("error", ""))
