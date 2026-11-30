"""Library runs for the canal X-band display figure (draw_xband_gain_library_only.py):
halo20_no_flat with the library's thermal noise (1.27e-15 W), powers added and coherent summing.
Config = v3_tests_capture/runs/halo20_no_flat/radar.json; scene = current canal_v3 world at the
capture spot, parts tagged flat left out.

    python3 results/canal/run_xband_runs.py
"""
import copy, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import canal_scene as S  # noqa: E402
import scenes  # noqa: E402

SCENE = "canal_v3_capture"
S.OUT = os.path.join(HERE, "v3_tests_capture")
S.RADAR_HEIGHT_M = scenes.radar_height(SCENE)
targets = scenes.world_targets(SCENE, drop_tags=("flat",))
base = json.load(open(os.path.join(S.OUT, "runs", "halo20_no_flat", "radar.json")))
for name, model in (("halo20_no_flat_noise", None), ("halo20_no_flat_coherent", "fmcw_hann_coherent"),
                    ("halo20_no_flat_coherent_noise", "fmcw_hann_coherent")):
    c = copy.deepcopy(base)
    if model:
        c["measurement"]["model"] = model
    if name.endswith("noise"):
        c["noise"]["model"] = "thermal"
        c["noise"]["parameters"]["power_w"] = 1.27e-15
    S.scan(name, c, targets)
