"""Convert fake_factors_<year>.json (from qcd_estimate.ipynb) into a correctionlib file.

Usage (from the repo root):
    python3 scripts/qcd/make_fake_cset.py scripts/qcd/qcd/2022preEE/fake_factors_2022preEE.json   analysis/data/fake_factors/2022preEE_fake_factors.json
    python3 scripts/qcd/make_fake_cset.py scripts/qcd/qcd/2022postEE/fake_factors_2022postEE.json analysis/data/fake_factors/2022postEE_fake_factors.json

Corrections in the output (all with flow = clamp: outside the range, the nearest bin is used):
    FT(syst, dR, njet)   syst: nominal, up_nj0, down_nj0, up_nj1, ... (one N_jet column shifted coherently)
    C_e(syst, pt)        syst: nominal, up, down
    C_mu(syst, pt)       syst: nominal, up, down
    bias(syst, njet)     syst: nominal, up, down
njet must already be capped at 2 (0, 1, >=2).
"""
import json
import sys
import correctionlib.schemav2 as cs

src, dst = sys.argv[1], sys.argv[2]
f = json.load(open(src))
NJ = len(f["njet_bins"])
NJ_EDGES = [-0.5, 0.5, 1.5, 2.5]


def ft_table(shift_nj=None, sign=0):
    vals = []
    for i in range(len(f["dR_edges"]) - 1):
        for j in range(NJ):
            v = f["FT"][i][j]
            if j == shift_nj:
                v += sign * f["FT_err"][i][j]
            vals.append(v)
    return cs.MultiBinning(nodetype="multibinning", inputs=["dR", "njet"],
                           edges=[f["dR_edges"], NJ_EDGES], content=vals, flow="clamp")


ft_cases = [cs.CategoryItem(key="nominal", value=ft_table())]
for j in range(NJ):
    for name, s in (("up", +1), ("down", -1)):
        ft_cases.append(cs.CategoryItem(key=f"{name}_nj{j}", value=ft_table(j, s)))

FT = cs.Correction(
    name="FT", version=1,
    description=f"Transfer factor OS/SS from the DR, per dR(e,mu) and N_jet ({f['year']})",
    inputs=[cs.Variable(name="syst", type="string"), cs.Variable(name="dR", type="real"),
            cs.Variable(name="njet", type="int")],
    output=cs.Variable(name="weight", type="real"),
    data=cs.Category(nodetype="category", input="syst", content=ft_cases),
)


def closure(name, edges, C, Cerr):
    def table(sign):
        return cs.Binning(nodetype="binning", input="pt", edges=edges,
                          content=[c + sign * e for c, e in zip(C, Cerr)], flow="clamp")
    return cs.Correction(
        name=name, version=1, description=f"Closure correction from the DR: {name} ({f['year']})",
        inputs=[cs.Variable(name="syst", type="string"), cs.Variable(name="pt", type="real")],
        output=cs.Variable(name="weight", type="real"),
        data=cs.Category(nodetype="category", input="syst", content=[
            cs.CategoryItem(key="nominal", value=table(0)),
            cs.CategoryItem(key="up", value=table(+1)),
            cs.CategoryItem(key="down", value=table(-1))]),
    )


def bias_table(sign):
    return cs.Binning(nodetype="binning", input="njet", edges=NJ_EDGES,
                      content=[b + sign * e for b, e in zip(f["bias"], f["bias_err"])], flow="clamp")


BIAS = cs.Correction(
    name="bias", version=1,
    description=f"Bias correction R_iso/R_anti from the anti-isolated-electron regions "
                f"({f['bias_mode']}, {f['year']})",
    inputs=[cs.Variable(name="syst", type="string"), cs.Variable(name="njet", type="int")],
    output=cs.Variable(name="weight", type="real"),
    data=cs.Category(nodetype="category", input="syst", content=[
        cs.CategoryItem(key="nominal", value=bias_table(0)),
        cs.CategoryItem(key="up", value=bias_table(+1)),
        cs.CategoryItem(key="down", value=bias_table(-1))]),
)

cset = cs.CorrectionSet(
    schema_version=2, description=f"jet -> l estimate in e-mu, {f['year']}",
    corrections=[FT, closure("C_e", f["pt_e_edges"], f["C_e"], f["C_e_err"]),
                 closure("C_mu", f["pt_mu_edges"], f["C_mu"], f["C_mu_err"]), BIAS])
text = cset.model_dump_json(exclude_unset=True) if hasattr(cset, "model_dump_json") else cset.json(exclude_unset=True)
open(dst, "w").write(text)
print("written:", dst)
