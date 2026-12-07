from pathlib import Path
import h5py, os
D = Path("./data")
files = sorted(D.glob("*.h5ad"))
print(f"파일 {len(files)}개\n")
bad = []
for p in files:
    mb = p.stat().st_size / 1e6
    try:
        h5py.File(p, "r").close()
        print(f"  OK    {p.name:32s} {mb:8.1f} MB")
    except OSError as e:
        want = ""
        m = str(e)
        if "stored_eof" in m:
            want = f"  (필요 {int(m.split('stored_eof =')[1].split(')')[0])/1e6:.1f} MB)"
        print(f"  잘림  {p.name:32s} {mb:8.1f} MB{want}")
        bad.append(p.name)
print()
if bad:
    print("다시 받을 파일:", ", ".join(bad))
else:
    print("전부 정상입니다.")
