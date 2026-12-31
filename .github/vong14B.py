import json
B = ("--model AT2 --ell 0.01 --grip clamp --split amor --sharpnotch --E 210000 --nu 0.3 --Gc 2.7 "
     "--n1 100 --u1 0.001 --notch geom --do-D")
def ca(tag, nhan, extra):
    return {"tag": f"{tag}_n{nhan}", "nhan": nhan, "ell": "0.01", "model": "AT2", "args": f"{B} {extra}"}
S = "--load surfing --steps 80 --umax 0.008 --nx 200 --maxbad 100000"
def surf(h, c):
    if h == 2:
        return ca(f"S14_{c}_hl2", 4, f"{S} --hspace {c}")
    k = {4: 1, 8: 2, 16: 3}[h]
    return ca(f"S14_{c}_hl{h}", 4, f"{S} --hspace {c} --refine-box 0.46,0.72,0.04 --refine-levels {k} "
                                   f"--surf-g {1 + 1 / (2 * h):g}")
C4 = ["dg0", "cg1nmax", "cg1nmean", "quad"]
C7 = ["dg0", "quad", "cg1", "cg1nmax", "cg1nmean", "cg1l2", "cg1avg"]
ds = {"surf-a": [surf(h, c) for h in (2, 4) for c in C4],
      "surf-b": [surf(8, c) for c in C4] + [surf(16, c) for c in ("dg0", "cg1nmax")]}
# surf-c (bo sung van hanh): cg1nmax chay truoc truong tai, dinh ra khoi hop x <= 0,72 -> hop dai 0,80
ds["surf-c"] = [dict(surf(h, "cg1nmax")) for h in (4, 8, 16)]
for c in ds["surf-c"]:
    c["tag"] = c["tag"].replace("S14_", "S14b_")
    c["args"] = c["args"].replace("0.46,0.72,0.04", "0.46,0.80,0.04")
for nx in (200, 400):
    ds[f"sent{nx}"] = [ca(f"T14_{c}_nx{nx}", 1 if c == "cg1" else 4,
                          f"--load tension --steps 800 --umax 0.008 --nx {nx} --hspace {c}") for c in C7]
for k, v in ds.items():
    json.dump(v, open(f".github/vong14-B-{k}.json", "w"), indent=1)
    print(k, len(v))
