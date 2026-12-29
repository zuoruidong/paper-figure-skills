"""Audit one two-chain standard protein pose. Python 3.10+, standard library."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from xml.sax.saxutils import escape

AA = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())
NONPOLAR = set("ALA VAL LEU ILE PHE TRP MET PRO TYR".split())
NEG = set("ASPOD1 ASPOD2 GLUOE1 GLUOE2".split())
POS = set("LYSNZ ARGNH1 ARGNH2".split())


def charge(k):
    key = k[1][:3] + k[2]
    return int(key in POS) - int(key in NEG)


def carbon(k):
    return k[1][:3] in NONPOLAR and k[2].startswith("C") and k[2] not in ("C", "CA")


def load(path, chains):
    atoms = {}
    models = 0
    for line in path.read_text().splitlines():
        if line.startswith("MODEL "):
            models += 1
        if not line.startswith("ATOM  ") or line[21] not in chains:
            continue
        aa = line[17:20].strip()
        if line[16] != " " or aa not in AA or models > 1:
            raise ValueError("Resolve models, alternate locations and modified residues first")
        k = (line[21], aa + line[22:27].strip(), line[12:16].strip())
        if k in atoms:
            raise ValueError(f"Duplicate atom {k}")
        if line[76:78].strip() in ("H", "D") or k[2].lstrip("0123456789").startswith(("H", "D")):
            continue
        atoms[k] = tuple(float(line[i:i+8]) for i in (30, 38, 46))
        if not all(map(math.isfinite, atoms[k])):
            raise ValueError("Invalid coordinates")
    if models > 1 or {k[0] for k in atoms} != set(chains):
        raise ValueError("Expected both chains in a single model")
    return atoms


def hydrogens(path, atoms, chains, allow):
    donors = {}
    matched = {}
    for line in path.read_text().splitlines():
        if not line.startswith("ATOM"):
            continue
        _, _, name, aa, ch, num, x, y, z, *_ = line.split()
        if ch not in chains:
            continue
        k = ch, aa + num, name
        point = tuple(map(float, (x, y, z)))
        if not all(map(math.isfinite, point)):
            raise ValueError("Invalid PQR coordinates")
        if name.lstrip("0123456789").startswith("H"):
            donors.setdefault(k[:2], []).append((name, point))
        elif k in atoms:
            if k in matched:
                raise ValueError(f"PQR mismatch at {k}")
            matched[k] = point
    if matched.keys() != atoms.keys() or {k[0] for k in donors} != set(chains):
        raise ValueError("Need matching heavy atoms and hydrogens on both chains")
    swaps = {"ASNOD1":"ND2","ASNND2":"OD1","GLNOE1":"NE2","GLNNE2":"OE1"}
    changes = []
    for k, point in matched.items():
        if math.dist(atoms[k], point) <= .01:
            continue
        partner = (*k[:2], swaps.get(k[1][:3]+k[2]))
        if (not allow or partner not in atoms or math.dist(atoms[partner], point) > .5
                or math.dist(atoms[k], matched[partner]) > .5):
            raise ValueError(f"PQR mismatch at {k}")
        changes.append(k)
    for k in changes:
        atoms[k] = matched[k]
    return donors, changes


def measure(atoms, chains, donors):
    # Spatial bins keep the comparison local.
    bins = {}
    pairs, angles = {}, []
    for k, p in atoms.items():
        if k[0] == chains[1]:
            bins.setdefault(tuple(math.floor(t/5) for t in p), []).append(k)
    from itertools import product
    for a, p in atoms.items():
        if a[0] != chains[0]:
            continue
        for cell in product(*(range(math.floor(t/5)-1, math.floor(t/5)+2) for t in p)):
            for b in bins.get(cell, []):
                d = math.dist(p, atoms[b])
                if d > 5:
                    continue
                r = pairs.setdefault((a[1], b[1]), {})
                def record(tag):
                    val = (d, a[2], b[2])
                    r[tag] = min(val, r.get(tag, val))
                record("near")
                if d <= 4 and charge(a)*charge(b) == -1:
                    record("S")
                if d <= 4.5 and carbon(a) and carbon(b):
                    record("P")
                if not donors or d > 3.5:
                    continue
                for u, v in ((a,b), (b,a)):
                    if u[2][0] not in "NO" or not v[2].startswith("O"):
                        continue
                    for name, h in donors.get(u[:2], []):
                        x, y = math.dist(atoms[u], h), math.dist(atoms[v], h)
                        if not (0 < x <= 1.2 and y > 0):
                            continue
                        cos = (x*x+y*y-d*d)/(2*x*y)
                        deg = math.degrees(math.acos(max(-1, min(1, cos))))
                        angles.append([*u, name, *v, round(d,3), round(deg,1), int(deg >= 150)])
                        if deg >= 150:
                            record("H")
    return pairs, angles


def matrix(pairs, chains, rank, assessed):
    axes = [sorted({p[i] for p in pairs}, key=lambda x: (int(''.join(c for c in x if c.isdigit())), x)) for i in (0,1)]
    w, h = max(620, 130+38*len(axes[1])), 195+25*len(axes[0])
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" font-family="sans-serif" font-size="13"><rect width="100%" height="100%" fill="white"/>']
    def label(x,y,s,rot=0,color="#15354b"):
        out.append(f'<text transform="translate({x} {y}) rotate({rot})" fill="{color}">{escape(s)}</text>')
    label(12,23,f"Pose {rank} | rows {chains[0]} / columns {chains[1]} | {len(pairs)} pairs within 5 Å")
    for j,b in enumerate(axes[1]):
        label(101+38*j,92,b,-55,"#734596")
    for i,a in enumerate(axes[0]):
        y = 117+25*i
        label(10,y,a,0,"#006d76")
        for j,b in enumerate(axes[1]):
            x = 90+38*j
            out.append(f'<rect x="{x}" y="{y-16}" width="38" height="25" fill="none" stroke="#deeaef"/>')
            if (a,b) in pairs:
                types = ''.join(t for t in 'HSP' if t in pairs[a,b])
                label(x+5,y,types or '•',0,'#a34014' if types else '#354e63')
    label(12,h-43,"S salt bridge | P hydrophobic | • other contact | candidate geometries")
    label(12,h-20,"H hydrogen bond | combined codes indicate overlap" if assessed else "Hydrogen bonds not assessed")
    return '\n'.join(out+['</svg>'])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("pose", type=Path)
    ap.add_argument("--chains", nargs=2, required=True)
    ap.add_argument("--rank", type=int, required=True)
    ap.add_argument("--pqr", type=Path)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--accept-amide-flips",action="store_true",help="Use verified paired Asn/Gln terminal flips for all measurements")
    args = ap.parse_args()
    if args.rank < 1 or len(set(args.chains)) != 2:
        ap.error("Use a positive rank and distinct chains")
    atoms = load(args.pose, args.chains)
    donors, changes = hydrogens(args.pqr, atoms, args.chains, args.accept_amide_flips) if args.pqr else ({}, [])
    pairs, angles = measure(atoms, args.chains, donors)
    counts = {t:sum(t in v for v in pairs.values()) for t in "HSP"}
    if not donors:
        counts["H"] = None
    info = dict(flipped_atoms=changes, rank=args.rank, chains=args.chains, pairs=len(pairs), candidate_pairs=counts,
                inputs=[dict(file=p.name, sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in (args.pose,args.pqr) if p])
    args.out.mkdir(parents=True, exist_ok=False)
    with (args.out/"contacts.csv").open("w", newline="") as f:
        w = csv.writer(f)
        tags = ["near","H","S","P"]
        w.writerow(["res1","res2"]+[t+"_"+s for t in tags for s in ("A_dist","atom1","atom2")])
        for k,r in sorted(pairs.items(),key=lambda item:item[1]["near"]):
            row = list(k)
            for t in tags:
                row.extend([round(r[t][0],3),*r[t][1:]] if t in r else [""]*3)
            w.writerow(row)
    with (args.out/"hydrogen_geometry.csv").open("w",newline="") as f:
        w = csv.writer(f)
        w.writerow("chainD resD donor hydrogen chainA resA acceptor DA_angstrom DHA_deg pass".split())
        w.writerows(angles)
    (args.out/"contacts.svg").write_text(matrix(pairs,args.chains,args.rank,bool(donors)))
    (args.out/"pose.json").write_text(json.dumps(info,indent=2))
    print(info["pairs"],counts)


if __name__ == "__main__":
    main()
