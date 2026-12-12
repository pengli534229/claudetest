"""Build report/index.html (self-contained, interactive SVG charts).
Usage: python gen_report.py <numpy_results_dir> <matlab_dir> <out_html>
Fig.2/Fig.3 reproductions come from the MATLAB runs (results_users.json, results_qam16.json);
the SAC trade-off and trigger statistics from the NumPy runs (tradeoff.json, sacstats.json)."""
import json
import sys
from pathlib import Path

res, mdir, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
L = lambda n: json.loads((res / f"{n}.json").read_text())
trade, sac = L("tradeoff"), L("sacstats")


def mat(name):
    rows = json.loads((mdir / f"results_{name}.json").read_text())
    if isinstance(rows, dict):
        rows = [rows]
    for r in rows:
        lab = r["det"]
        if r.get("snrdef") == "peruser":
            lab += " [per-user Eb/N0]"
        r["label"] = lab
    return rows


users, qam = mat("users"), mat("qam16")

PAL = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
PALD = ["#338ced", "#e76624", "#00a888", "#d28e05", "#e24d8b", "#0aac23", "#9887ef", "#eb6263"]


def series(rows, labels, x, styles=None):
    out = []
    for i, lab in enumerate(labels):
        pts = sorted((r[x], r["ber"], r["nerr"]) for r in rows if r["label"] == lab)
        st = (styles or {}).get(lab, {})
        out.append(dict(name=st.get("name", lab), c=st.get("c", i), dash=st.get("dash", 0),
                        pts=[[p[0], p[1], p[2]] for p in pts]))
    return out


ch = {}
ch["users"] = dict(
    x="Number of users K (N_R = 4)", y="BER", logy=True,
    s=series(users, ["LMMSE", "SIC", "MF-SIC M=2", "MF-SIC M=4", "MF-SIC M=4 posterior",
                     "MB-MF-SIC L=2", "MB-MF-SIC L=4", "ML"], "K",
             {"MF-SIC M=4 posterior": dict(name="MF-SIC M=4, posterior SAC (new)")}))
ch["axis"] = dict(
    x="Number of users K (N_R = 4)", y="BER", logy=True,
    s=series(users, ["SIC", "MF-SIC M=4", "ML", "SIC [per-user Eb/N0]", "MF-SIC M=4 [per-user Eb/N0]",
                     "ML [per-user Eb/N0]"], "K",
             {"SIC": dict(name="SIC, total power", c=0), "MF-SIC M=4": dict(name="MF-SIC, total power", c=1),
              "ML": dict(name="ML, total power", c=2),
              "SIC [per-user Eb/N0]": dict(name="SIC, per user", c=0, dash=1),
              "MF-SIC M=4 [per-user Eb/N0]": dict(name="MF-SIC, per user", c=1, dash=1),
              "ML [per-user Eb/N0]": dict(name="ML, per user", c=2, dash=1)}))
ch["qam"] = dict(
    x="Eb/N0 (dB), total-power definition", y="BER", logy=True,
    s=series(qam, ["SIC", "MF-SIC M=2 dth=0.15", "MF-SIC M=4 dth=0.15", "MF-SIC M=8 dth=0.15",
                   "MB-MF-SIC M=8 dth=0.15 L=2", "MB-MF-SIC M=8 dth=0.15 L=6", "ML"], "ebn0"))
ch["qamfix"] = dict(
    x="Eb/N0 (dB), total-power definition", y="BER", logy=True,
    s=series(qam, ["SIC", "SIC [unbiased slicer]", "MF-SIC M=8 dth=0.15",
                   "MF-SIC M=8 dth=0.15 [unbiased slicer]",
                   "MF-SIC M=8 [unbiased + posterior SAC 0.05]", "ML"], "ebn0",
             {"SIC": dict(name="SIC, paper slicer", c=0),
              "SIC [unbiased slicer]": dict(name="SIC, unbiased slicer", c=0, dash=1),
              "MF-SIC M=8 dth=0.15": dict(name="MF-SIC M=8, paper", c=1),
              "MF-SIC M=8 dth=0.15 [unbiased slicer]": dict(name="MF-SIC M=8, unbiased slicer", c=1, dash=1),
              "MF-SIC M=8 [unbiased + posterior SAC 0.05]": dict(name="MF-SIC M=8, unbiased + posterior SAC", c=2),
              "ML": dict(name="ML", c=7)}))
for K in (4, 6):
    rows = [dict(r, x=100 * r["trig"]) for r in trade if r["K"] == K]
    ch[f"trade{K}"] = dict(
        x="Layers sent to MF (%)", y="BER", logy=True, logx=True,
        s=series(rows, ["distance, biased u (paper)", "distance, unbiased u", "posterior P(error) (new)"], "x",
                 {"distance, unbiased u": dict(c=2), "posterior P(error) (new)": dict(c=1)}))
        # colour 1 = orange to separate new from paper

idd_path = mdir / "results_idd.json"
idd_tbl = ""
if idd_path.exists():
    idd = json.loads(idd_path.read_text())
    for r in idd:
        r["label"] = f"{r['det']} it{r['iter']}"
    NI = max(r["iter"] for r in idd)
    sty = {"SC": dict(c=0), "SC (2010 code)": dict(c=0, dash=1), "SIC-SC": dict(c=2),
           "MF-SIC-SC (fixed)": dict(c=1), "MF-SIC-SC (2010 code)": dict(c=1, dash=1),
           "MF-SIC list-LLR + SC (new)": dict(c=6), "Single-user bound": dict(c=7)}
    def iddser(dets, it):
        return series(idd, [f"{d} it{it}" for d in dets], "ebn0",
                      {f"{d} it{it}": dict(sty[d], name=d) for d in dets})
    ch["idd1"] = dict(x="Eb/N0 per user per receive antenna (dB)", y="BER", logy=True,
                      s=iddser(["SC", "SIC-SC", "MF-SIC-SC (fixed)", "MF-SIC list-LLR + SC (new)", "Single-user bound"], 1))
    ch["iddN"] = dict(x="Eb/N0 per user per receive antenna (dB)", y="BER", logy=True,
                      s=iddser(["SC", "SC (2010 code)", "MF-SIC-SC (fixed)", "MF-SIC-SC (2010 code)",
                                "MF-SIC list-LLR + SC (new)", "Single-user bound"], NI))
    e0 = float(sys.argv[4]) if len(sys.argv) > 4 else -2.0
    its = []
    for d in ["SC", "SC (2010 code)", "SIC-SC", "MF-SIC-SC (fixed)", "MF-SIC-SC (2010 code)", "MF-SIC list-LLR + SC (new)"]:
        pts = sorted((r["iter"], r["ber"], r["nerr"]) for r in idd if r["det"] == d and r["ebn0"] == e0)
        its.append(dict(name=d, c=sty[d]["c"], dash=sty[d].get("dash", 0), pts=[list(p) for p in pts]))
    ch["iddit"] = dict(x=f"Iteration (Eb/N0 = {e0:g} dB)", y="BER", logy=True, s=its)
    E = sorted({r["ebn0"] for r in idd})
    abl = ["SC", "SC (variance bug only)", "SC (scaling bugs only)", "SC (2010 code)"]
    def b(d, e, it):
        for r in idd:
            if r["det"] == d and r["ebn0"] == e and r["iter"] == it:
                return f"{r['ber']:.1e}" if r["nerr"] else "0"
        return ""
    idd_tbl = ("<thead><tr><th>SC variant, iteration " + str(NI) + "</th>" + "".join(f"<th>{e:g} dB</th>" for e in E)
               + "</tr></thead><tbody>" + "".join("<tr><td>" + d + "</td>" + "".join(f"<td>{b(d, e, NI)}</td>" for e in E) + "</tr>" for d in abl)
               + "</tbody>")

sac_rows = [r for r in sac if r["label"].endswith("[total]")]
sac_tbl = "".join(
    f"<tr><td>{r['ebn0']:.0f} dB</td>" + "".join(f"<td>{100 * v:.2f}</td>" for v in r["per_layer"])
    + f"<td>{100 * r['mean']:.2f}</td></tr>" for r in sorted(sac_rows, key=lambda r: r["ebn0"]))

def g(rows, lab, key, val):
    for r in rows:
        if r["label"] == lab and r[key] == val:
            return r["ber"]
    return float("nan")

k4 = {lab: g(users, lab, "K", 4) for lab in ["SIC", "MF-SIC M=4", "ML", "MB-MF-SIC L=4"]}

html = (Path(__file__).with_name("report_template.html").read_text()
        .replace("/*DATA*/", "const CH=" + json.dumps(ch) + ";const PAL=" + json.dumps(PAL) + ";const PALD=" + json.dumps(PALD) + ";")
        .replace("<!--SAC-->", sac_tbl).replace("<!--IDDABL-->", idd_tbl)
        .replace("{SIC4}", f"{k4['SIC']:.1e}").replace("{MF4}", f"{k4['MF-SIC M=4']:.1e}")
        .replace("{ML4}", f"{k4['ML']:.1e}").replace("{MB4}", f"{k4['MB-MF-SIC L=4']:.1e}"))
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(html)
print("wrote", out, len(html), "bytes")
