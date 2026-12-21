"""Python projesinden regresyon paketini çağırma (inst/cli.R JSON köprüsü). Uydurma veri.

Çalıştır: py ornekler/python_kopru.py
"""
import json
import subprocess
import sys
from pathlib import Path

RSCRIPT = r"C:\Program Files\R\R-4.5.2\bin\Rscript.exe"
CLI = Path(__file__).resolve().parents[1] / "inst" / "cli.R"   # kurulu pakette: system.file("cli.R", package="regresyon")


def r_cagir(islem: str, **argumanlar) -> dict:
    girdi = json.dumps({"islem": islem, "argumanlar": argumanlar}, ensure_ascii=False)
    p = subprocess.run([RSCRIPT, str(CLI), "-"], input=girdi.encode("utf-8"), capture_output=True)
    sonuc = json.loads(p.stdout.decode("utf-8"))
    if p.returncode != 0:
        raise RuntimeError(sonuc["hata"])
    return sonuc


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")   # Windows konsolu cp1254: β, ² basılabilsin
    veri = {"reklam": [2, 4, 5, 7, 8, 10, 11, 13, 14, 16],
            "satis": [21, 25, 30, 31, 37, 40, 41, 47, 50, 52]}
    s = r_cagir("coklu_regresyon", model="satis ~ reklam", veri=veri)
    print(f"F = {s['deger']:.3f}, p = {s['p']:.3g}, f² = {s['etki']['deger']:.2f}")
    for k in s["ek"]["katsayilar"]:
        print(f"  {k['terim']}: {k['tahmin']:.4f} [{k['alt']:.4f}, {k['ust']:.4f}]")
    for v in s["varsayimlar"]:
        print(" ", v["ad"], "->", v["saglandi"])
    print(s["yorum"])
