"""Optional Streamlit interaction and export checks, run with the dashboard extra."""

import csv
import json
import tomllib
from io import BytesIO, StringIO
from pathlib import Path

import numpy as np
import pytest

from aerolab import NACA4, analysis, solve

st = pytest.importorskip("streamlit")
AppTest = pytest.importorskip("streamlit.testing.v1").AppTest
Image = pytest.importorskip("PIL.Image")
ROOT = Path(__file__).resolve().parents[1]


def app():
    at = AppTest.from_file(str(ROOT / "streamlit_app.py"), default_timeout=30).run()
    assert not at.exception and not at.error
    return at


def test_local_config():
    config = tomllib.loads((ROOT / ".streamlit/config.toml").read_text("utf-8"))
    server = config["server"]
    assert server["address"] == config["browser"]["serverAddress"] == "127.0.0.1"
    assert server["allowedHosts"] == ["127.0.0.1"]
    assert server["enableCORS"] and server["enableXsrfProtection"]
    assert config["browser"]["gatherUsageStats"] is False


def test_form_reset_invalid_input_and_numerical_failure(monkeypatch):
    at = app()
    assert at.metric[0].value == "0.739476"  # B3 2412 at +4°, 320 panels
    at.text_input(key="code").set_value("0012")
    at.number_input(key="alpha").set_value(0.0)
    at.button[0].click().run()
    assert not at.exception and abs(float(at.metric[0].value)) == 0
    at.text_input(key="code").set_value("12")
    at.button[0].click().run()
    assert "four ASCII digits" in at.error[0].value
    assert not at.metric and not at.download_button
    at.button[1].click().run()
    assert not at.exception and not at.error
    assert at.text_input(key="code").value == "2412"
    assert at.number_input(key="alpha").value == 4.0

    def fail(*args, **kwargs):
        raise np.linalg.LinAlgError("private internal error")

    monkeypatch.setattr(analysis, "solve", fail)
    at.button[0].click().run()
    assert not at.exception and not at.metric and not at.download_button
    assert "Solver failed for NACA 2412" in at.error[0].value
    assert "private" not in at.error[0].value


def test_views_and_submitted_settings_survive_navigation():
    at = app()
    at.pills[0].select("Compare airfoils").run()
    at.text_input(key="other").set_value("4412")
    at.select_slider(key="panels").set_value(40)
    at.button[0].click().run()
    assert list(at.dataframe[0].value["Section"]) == ["2412", "4412"]
    at.pills[0].select("Single airfoil").run()
    at.button[0].click().run()  # Hidden inputs should retain their submitted values.
    at.pills[0].select("Compare airfoils").run()
    assert at.text_input(key="other").value == "4412"
    assert list(at.dataframe[0].value["N"]) == [40, 40]
    at.pills[0].select("Angle sweep").run()
    at.number_input(key="start").set_value(7.0)
    at.button[0].click().run()
    assert at.error and not at.download_button
    at.number_input(key="start").set_value(-6.0)
    at.number_input(key="samples").set_value(3)
    at.button[0].click().run()
    assert list(at.dataframe[0].value["α (°)"]) == [-6.0, 0.0, 6.0]
    at.pills[0].select("Mesh refinement").run()
    assert list(at.dataframe[0].value["N"]) == [40, 80, 160, 320, 640]
    assert len(at.download_button) == 3
    at.pills[0].select("Theory & verification").run()
    assert not at.exception and not at.download_button
    assert "wrong sign" in at.warning[0].value
    at.pills[0].select("Angle sweep").run()
    assert at.number_input(key="samples").value == 3


def test_download_payloads_match_submitted_case(monkeypatch):
    payloads = {}
    download = st.download_button

    def capture(label, data, name, mime, **kw):
        payloads[label] = data
        return download(label, data, name, mime, **kw)

    monkeypatch.setattr(st, "download_button", capture)
    at = app()
    payloads.clear()
    at.text_input(key="code").set_value("0012")
    at.number_input(key="alpha").set_value(-3.5)
    at.number_input(key="speed").set_value(17.5)
    at.number_input(key="chord").set_value(1.5)
    at.select_slider(key="panels").set_value(80)
    at.checkbox(key="flow").check()
    at.button[0].click().run()
    assert not at.exception and len(at.download_button) == 4
    expected = solve(NACA4("0012", 1.5), alpha_deg=-3.5, speed=17.5, n_panels=80)
    total = next(csv.DictReader(StringIO(payloads["Summary CSV"].decode())))
    assert float(total["cl_pressure"]) == expected.cl
    assert float(total["circulation_m2_s"]) == expected.circulation
    panels = list(csv.DictReader(StringIO(payloads["Surface CSV"].decode())))
    assert [float(row["cp"]) for row in panels] == list(expected.cp)
    for name in ("Figure PNG", "Flow PNG"):
        with Image.open(BytesIO(payloads[name])) as image:
            assert image.format == "PNG"
            info = json.loads(image.info["Description"])
            assert info["cases"] == [
                dict(
                    naca="0012", chord_m=1.5, speed_m_s=17.5, alpha_deg=-3.5, panels=80
                )
            ]
            assert info["trailing_edge"] == "closed (-0.1036)"
            image.verify()
