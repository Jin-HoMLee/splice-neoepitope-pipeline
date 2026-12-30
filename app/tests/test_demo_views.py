"""Offline workbench contract: display units, unavailable comparisons and file identity."""

import json
import runpy
import sys
import unittest
from unittest.mock import MagicMock, patch

from app import demo_data


def render(section, display="Counts", stage="peptides"):
    # Record Streamlit output without starting a browser or requiring the UI environment.
    st = MagicMock()
    st.radio.return_value = section
    st.columns.side_effect = lambda sizes, *, vertical_alignment="top": [
        MagicMock() for _ in range(sizes if isinstance(sizes, int) else len(sizes))
    ]
    st.selectbox.side_effect = lambda label, choices, **kwargs: {
        "Display": display, "Inspect stage": stage,
    }.get(label, choices[0])
    modules = {"streamlit": st, "streamlit.components": st.components, "streamlit.components.v1": st.components.v1}
    with patch.dict(sys.modules, modules):
        runpy.run_module("app.streamlit_app")
    return st


class DemoViews(unittest.TestCase):
    def test_display_round_trip_keeps_other_units_and_inspection(self):
        for display, values in [("Counts", ["124", "72", "38"]),
                                ("Percent of raw", ["100%", "58.1%", "30.6%"]),
                                ("Counts", ["124", "72", "38"])]:
            ui = render("Overview", display)
            self.assertEqual([c.kwargs["text"] for c in ui.progress.call_args_list], [
                f"Raw junctions: {values[0]}", f"Above depth: {values[1]}", f"Tumor-exclusive: {values[2]}",
            ])
            ui.write.assert_any_call("Peptides: 16 · Top presenters: 6 (counts only)")
            self.assertIn("peptides_novel.tsv", ui.markdown.call_args.args[0])

    def test_zero_raw_has_no_percentages(self):
        data = demo_data.load_demo()
        for row in data["funnel"][:3]:
            row["count"] = 0
        with patch.object(demo_data, "load_demo", return_value=data):
            ui = render("Overview", "Percent of raw")
        ui.info.assert_called_once_with("Not available: no raw junctions.")
        ui.progress.assert_not_called()

    def test_only_unsupported_comparisons_are_disabled(self):
        overview = render("Overview")
        history = render("Run history")
        disabled = {c.args[0] for ui in (overview, history) for c in ui.selectbox.call_args_list
                    if c.kwargs.get("disabled")}
        self.assertEqual(disabled, {"Evidence scope", "Depth view", "Run", "Path status"})
        history.components.v1.html.assert_called_once()

    def test_provenance_identifies_the_verified_example_instead_of_a_command(self):
        ui = render("Provenance")
        data = json.loads(demo_data.DEMO_PATH.read_bytes())
        manifest = json.loads(demo_data.DEMO_MANIFEST_PATH.read_bytes())
        ui.write.assert_any_call(f"Synthetic example: {data['metadata']['run_id']}")
        ui.code.assert_any_call(data["provenance"]["code_revision"], language=None)
        ui.code.assert_any_call(manifest["files"]["demo.json"], language=None)
        self.assertNotIn("Exact command", ui.tabs.call_args.args[0])
        self.assertFalse(any(c.kwargs.get("language") == "shell" for c in ui.code.call_args_list))

    def test_extra_space_is_rejected_before_provenance_is_shown(self):
        raw = demo_data.DEMO_PATH.read_bytes()
        with patch.object(type(demo_data.DEMO_PATH), "read_bytes", return_value=raw + b" "):
            with self.assertRaisesRegex(demo_data.DemoFixtureError, "checksum mismatch"):
                render("Provenance")
