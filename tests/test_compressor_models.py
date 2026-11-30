"""The three R600a compressor maps (Recip-S, Recip-M, Recip-L) and seventeen more catalogue sizes (their swept volumes on
the nearest of those maps): swept volumes, the model list, the browser copy of the fits, and the cycle on each compressor (Python
and JavaScript agree)."""
import json
import shutil
import subprocess
from pathlib import Path

import pytest

from HeatPumpLab.cycles.ConventionalHeatPump import (
    DISPLACEMENT_50HZ_M3H, R600A_COEFFICIENTS, recip_models, recip_r600a,
)
from test_steam_hot_water import WATER, node_toy, steam_model

ROOT = Path(__file__).resolve().parents[1]
JS = ROOT / "apps" / "src" / "steam" / "sghp_model.js"
MODELS = ("Recip-S", "Recip-M", "Recip-L")


def node_json(script):
    node = shutil.which("node")
    if node is None or not JS.exists():
        pytest.skip("node or sghp_model.js not available")
    out = subprocess.run([node, "-e", f"const S = require({json.dumps(str(JS))});" + script],
                         capture_output=True, text=True, check=True)
    return json.loads(out.stdout)


def test_every_model_has_a_swept_volume():
    assert recip_models() == list(MODELS)                                   # smallest first
    assert set(DISPLACEMENT_50HZ_M3H) == set(R600A_COEFFICIENTS) == set(MODELS)
    assert DISPLACEMENT_50HZ_M3H == {"Recip-S": 13.42, "Recip-M": 56.25, "Recip-L": 151.6}
    for m in MODELS:
        comp = recip_r600a(m)
        assert comp.name == m and comp.displacement_m3h == DISPLACEMENT_50HZ_M3H[m]
    assert recip_r600a("Recip-S", displacement_m3h=None).displacement_m3h is None   # size-less still possible
    with pytest.raises(KeyError, match="available"):
        recip_r600a("Recip-XL")


def test_browser_copy_of_the_fits():
    js = node_json("console.log(JSON.stringify({c: S.COEFFS, d: S.DISPLACEMENT_50HZ, "
                   "e: Object.keys(S.COEFFS).map(m => [m, S.compressorMap(m).displacement_m3h, "
                   "[[-5, 40], [20, 90], [45, 115]].map(([a, b]) => [S.compressorMap(m).eta_is(a, b), S.compressorMap(m).eta_vol(a, b)])])}));")
    assert list(js["c"]) == list(MODELS) and js["d"] == DISPLACEMENT_50HZ_M3H
    for m in MODELS:
        assert js["c"][m]["vol"] == list(R600A_COEFFICIENTS[m]["volumetric"])
        assert js["c"][m]["is"] == list(R600A_COEFFICIENTS[m]["isentropic"])
    for m, disp, pts in js["e"]:
        py = recip_r600a(m)
        assert disp == DISPLACEMENT_50HZ_M3H[m]
        for (a, b), (eis, evol) in zip([(-5, 40), (20, 90), (45, 115)], pts):
            assert eis == pytest.approx(py.eta_is(a, b), rel=1e-12) and evol == pytest.approx(py.eta_vol(a, b), rel=1e-12)


def test_the_models_differ():
    eta = {m: recip_r600a(m).eta_is(20.0, 90.0) for m in MODELS}
    assert len({round(v, 4) for v in eta.values()}) == 3


def test_cycle_on_each_compressor_matches_the_browser():
    for model in MODELS:
        check_cycle(model)


def check_cycle(model):
    from HeatPumpLab.cycles.ConventionalHeatPump import compressor_map
    comp = compressor_map(model, basis="temperature")
    py = steam_model(Q_heat_kW=None, loss_UA_kWK=0.0, compressor=comp).solve()
    assert py.success, py.message
    r = py.report
    # mass flow = swept volume x volumetric efficiency x suction density
    rho = py.states["suction"]["D"]
    assert r["m_dot_kgs"] == pytest.approx(comp.displacement_m3h / 3600 * r["eta_vol"] * rho, rel=1e-9)
    js = node_toy(f"const base = {json.dumps(WATER | {'dT_superheat': 5.0})};"
                   f"const r = S.solve(toy, base, S.compressorMap({json.dumps(model)}, {{map_basis: 'temperature'}}), 0.0);"
                   "console.log(JSON.stringify(r.success ? r.report : {msg: r.message}));")
    for k in ("COP", "Q_heat_kW", "m_dot_kgs", "eta_is_overall", "eta_vol", "W_electric_kW"):
        assert js[k] == pytest.approx(r[k], rel=1e-9), k


def test_heat_output_scales_with_size():
    q = {m: steam_model(Q_heat_kW=None, loss_UA_kWK=0.0, compressor=recip_r600a(m, basis="temperature")).solve().report["Q_heat_kW"]
         for m in MODELS}
    assert q["Recip-S"] < q["Recip-M"] < q["Recip-L"]



# ---------------------------------------------------------------- more sizes (catalogue displacements, nearest map)

def test_scaled_catalogue():
    from HeatPumpLab.cycles.ConventionalHeatPump import (
        SCALED_DATA, SCALED_DISPLACEMENT_50HZ_M3H, compressor_map, compressor_models, recip_scaled, scaled_base,
        scaled_models,
    )
    models = scaled_models()
    assert len(models) == 17 and models[0] == "Recip-42.81" and models[-1] == "Recip-244.78"
    assert list(SCALED_DATA) == models                                                     # listed smallest first
    assert compressor_models() == list(MODELS) + models and recip_models() == list(MODELS)   # the R600a list unchanged
    for m, (group, v50, v60, cyl, bore, stroke, p_max) in SCALED_DATA.items():
        assert m == f"Recip-{v50:.2f}" and group == f"{cyl} cyl · {stroke} mm"             # named by swept volume
        # cylinders x bore x stroke at 1450 rpm reproduces the catalogue swept volume; 60 Hz is 6/5 of it
        assert cyl * 3.141592653589793 / 4 * (bore / 1e3) ** 2 * stroke / 1e3 * 1450 * 60 == pytest.approx(v50, abs=0.006), m
        assert v60 == pytest.approx(1.2 * v50, abs=0.011), m
        comp = recip_scaled(m)
        assert comp.name == m and comp.displacement_m3h == v50 == SCALED_DISPLACEMENT_50HZ_M3H[m]
        assert compressor_map(m).displacement_m3h == v50
        assert comp.limits["T_dis_max"] == 160.0 and comp.limits["w_swept_max_kJm3"] == pytest.approx(p_max / v50 * 3600, abs=0.05)
        assert comp.limits["P_dis_max_bar"] == recip_r600a(scaled_base(m)).limits["P_dis_max_bar"]
    assert recip_scaled("Recip-42.81", displacement_m3h=None).displacement_m3h is None
    assert compressor_map("Recip-L").displacement_m3h == 151.6
    with pytest.raises(KeyError, match="available"):
        recip_scaled("Recip-999")


def test_scaled_sizes_use_the_nearest_map():
    """No published efficiency map: each catalogue size is the Recip map nearest in swept volume, at its own
    displacement (Recip-M up to 102.35 m3/h, Recip-L from 113.74 m3/h; none is nearer Recip-S)."""
    from HeatPumpLab.cycles.ConventionalHeatPump import recip_scaled, scaled_base, scaled_models
    bases = {m: scaled_base(m) for m in scaled_models()}
    assert [m for m, b in bases.items() if b == "Recip-M"] == scaled_models()[:8]
    assert [m for m, b in bases.items() if b == "Recip-L"] == scaled_models()[8:]
    for m in ("Recip-42.81", "Recip-102.35", "Recip-113.74", "Recip-244.78"):
        comp, base = recip_scaled(m), recip_r600a(bases[m])
        for a, b in ((-5, 40), (20, 90), (45, 115)):
            assert comp.eta_is(a, b) == base.eta_is(a, b) and comp.eta_vol(a, b) == base.eta_vol(a, b)
        assert comp.envelope == base.envelope and comp.extension is base.extension
    one = steam_model(Q_heat_kW=None, loss_UA_kWK=0.0, compressor=recip_r600a("Recip-L", basis="temperature")).solve().report
    big = steam_model(Q_heat_kW=None, loss_UA_kWK=0.0, compressor=recip_scaled("Recip-244.78", basis="temperature")).solve().report
    f = 244.78 / 151.6
    for k in ("Q_heat_kW", "m_dot_kgs", "W_electric_kW", "Q_cond_kW"):
        assert big[k] == pytest.approx(f * one[k], rel=1e-9), k
    assert big["COP"] == pytest.approx(one["COP"], rel=1e-12)


def test_browser_copy_of_the_scaled_sizes():
    from HeatPumpLab.cycles.ConventionalHeatPump import SCALED_DATA, compressor_models, recip_scaled, scaled_base
    js = node_json("console.log(JSON.stringify({models: S.MODELS, "
                   "e: Object.keys(S.SCALED).map(m => { const c = S.compressorMap(m); return [m, S.SCALED[m], c.displacement_m3h, c.limits,"
                   " c.efficiency_from, c.eta_is(20, 90), c.eta_vol(20, 90)]; })}));")
    assert js["models"] == compressor_models()
    assert [e[0] for e in js["e"]] == list(SCALED_DATA)
    for m, (v50, p_max), disp, limits, eff_from, eis, evol in js["e"]:
        d = SCALED_DATA[m]
        assert (v50, p_max) == (d[1], d[6]) and disp == d[1] and eff_from == scaled_base(m)
        py = recip_scaled(m)
        assert limits == py.limits
        assert eis == pytest.approx(py.eta_is(20, 90), rel=1e-12) and evol == pytest.approx(py.eta_vol(20, 90), rel=1e-12)


@pytest.mark.parametrize("model", ["Recip-42.81", "Recip-244.78"])
def test_cycle_on_a_scaled_size_matches_the_browser(model):
    check_cycle(model)
