import copy, pytest
from metaltwin import plant as pl
@pytest.mark.parametrize("k", pl.TEMPLATES)
def test_template_balance(k):
    r = pl.simulate(pl.template(k)); s = r["summary"]; assert s["product_tph"] == pytest.approx(s["target_tph"], rel=1e-5) and s["worst_unit_residual_t_h"] < 1e-6 and s["element_residual_max"] < 1e-6 and s["bottleneck_utilisation"] < 1 and not r["warnings"]
def T(): return pl.template("hsm")
def test_insert_custom():
    c = T(); n = c["nodes"]; i = [x["id"] for x in n].index("coiler"); n.insert(i, dict(id="extra", type="custom", params={"yield_": .9, "elec": 100}, inputs=[dict(id="runout_table", share=1)])); n[i + 1]["inputs"] = [dict(id="extra", share=1)]
    a, b = pl.simulate(T())["summary"], pl.simulate(c)["summary"]; assert b["yield_"] < a["yield_"] and b["electricity_kWh_t"] > a["electricity_kWh_t"] + 90 and b["element_residual_max"] < 1e-6
def test_capacity(): c = T(); c["target_mtpa"] = 9; r = pl.simulate(c); assert r["summary"]["bottleneck_utilisation"] > 1 and any("capacity" in w for w in r["warnings"])
@pytest.mark.parametrize("f,m", [(lambda n: n[1].update(inputs=[dict(id="x")]), "unknown unit"), (lambda n: n[1].update(inputs=[dict(id="coiler")]), "loop"), (lambda n: n[2].update(type="zzz"), "unknown unit type"), (lambda n: n[1]["params"].update(length=9999), "length"), (lambda n: n[1]["params"].update(zz=1), "not a parameter"), (lambda n: n[3].update(id="slab_yard"), "unique"), (lambda n: n[2].update(inputs=[]), "no feed")])
def test_bad_flowsheets(f, m):
    c = T(); f(c["nodes"])
    with pytest.raises(ValueError, match=m): pl.simulate(c)
def test_overdrawn_branch():
    c = T(); c["nodes"].append(dict(id="s", type="slitter", params={}, inputs=[dict(id="runout_table", share=.5)]))
    with pytest.raises(ValueError, match="shares"): pl.simulate(c)
def test_merge(): c = pl.template("hsm_crm"); c["nodes"].append(dict(id="ship", type="slitter", params={}, inputs=[dict(id="temper_mill", share=1), dict(id="temper_mill_2", share=1)])); r = pl.simulate(c); assert r["summary"]["element_residual_max"] < 1e-6
def test_zinc_closure(): r = pl.simulate(pl.template("hsm_crm")); z = next(e for e in r["elements"] if e["element"] == "Zn"); assert z["in_t_h"] > 0 and abs(z["residual"]) < 1e-9
def test_campaign(): a = pl.campaign(pl.template("hsm"), hours=24); assert abs(a["summary"]["residual_t"]) < 1e-6 and a["summary"]["product_t"] > 0 and a == pl.campaign(pl.template("hsm"), hours=24)
def test_mill_limits_warn(): c = T(); next(n for n in c["nodes"] if n["id"] == "finishing_mill")["params"] = dict(limit_MN=3); assert any("MN limit" in w for w in pl.simulate(c)["warnings"])
