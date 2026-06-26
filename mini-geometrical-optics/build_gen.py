
import os
BASE = "F:/nano-everything/mini-pure-physics/5. mini-optics-photonics/mini-geometrical-optics"
total = 0
def W(sub, name, content):
    global total
    path = os.path.join(BASE, sub, name)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        f.write(content)
    n = len(content.splitlines())
    total += n
    print(f"  {sub}/{name}: {n} lines")
    return n
