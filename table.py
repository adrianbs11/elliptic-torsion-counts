"""Compare the recorded runs and generate Table 4. Uses only the standard library."""
import csv
from decimal import Decimal as D
from pathlib import Path

out = Path("results")
def read(name):
    with (out / (name + ".csv")).open(newline="") as stream:
        return {r["G"]: r for r in csv.DictReader(stream)}

def format_value(v):
    if not v:
        return ""
    return format(D(v), ".8f") if D(v) else "0"

def tex_group(g):
    if "x" in g:
        return "$C_2\\times C_" + g[-1] + "$"
    return "$C_{" + g + "}$"

def main():
    if not __debug__:
        raise RuntimeError("Use Python without -O so all checks run.")
    base, fine = read("base"), read("fine")
    a,b = read("base_factors"),read("fine_factors")
    assert base.keys()==fine.keys()==a.keys()==b.keys() and len(fine)==15
    cols = ["A+","A-","B+","B-","C+","C-","c_Delta","c_N"]
    delta=[]
    rows=[]
    tex=[]
    for g,r in fine.items():
        for name in ["D2","D3","D5","D7","C2","C3","C5","C7"]:
            assert D(a[g][name])==D(b[g][name]),(g,name)
        cells=[]
        for name in cols:
            v,u = r[name],base[g][name]
            assert bool(v)==((g=="1")==(name in cols[-2:]))
            assert format_value(v)==format_value(u),(g,name,v,u)
            if v:
                delta.append(abs(D(v)-D(u)))
                zero = (name[0]=="A" and (g not in ("2","3","4","6")
                        or (name=="A-" and g!="3"))) or ("x" in g and name.endswith("-"))
                assert (D(v)==0)==zero,(g,name)
            cells.append(format_value(v))
        rows.append([g]+cells)
        if g=="1":
            totals=(r"$\{0\}$ & \multicolumn{4}{c}{$c_\Delta\approx "
                    + cells[-2]+r"$} & \multicolumn{2}{c@{}}{$c_N\approx "+cells[-1]+r"$}\\")
        else:
            tex.append(tex_group(g)+" & "+" & ".join("$"+s+"$" for s in cells[:6])+r"\\")
    assert len(delta)==86
    print("Largest absolute difference across 86 entries:",max(delta))
    print("Discriminant ratio divided by log X:",2*D(fine["3"]["A+"])/D(fine["2x2"]["B+"]))
    print("Conductor ratio:",(D(fine["3"]["C+"])+D(fine["3"]["C-"]))/D(fine["2x2"]["C+"]))
    with (out/"coefficients.csv").open("w",newline="") as stream:
        csv.writer(stream).writerows([["G"]+cols]+rows)
    (out/"rows.tex").write_text("\n".join(tex+[r"\midrule",totals])+"\n")

if __name__=="__main__":
    main()
