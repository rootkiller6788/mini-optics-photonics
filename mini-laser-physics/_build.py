import os, sys
BASE = os.path.dirname(os.path.abspath(__file__))

def w(relpath, content):
    path = os.path.join(BASE, relpath)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(content)
    n = content.count(chr(10))
    print(f"  Wrote {relpath}: {n} lines")
    return n

total = 0
