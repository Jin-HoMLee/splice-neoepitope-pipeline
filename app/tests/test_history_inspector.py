"""Run history must expose the same immediate connections without tracing edges."""

from unittest.mock import Mock
from xml.etree import ElementTree as ET

import pytest

from app.dag_component import EDGES, NODES, render_dag


@pytest.fixture
def inspector():
    components = Mock()
    render_dag(components)
    document = components.html.call_args.args[0]
    # The inspector is a self-contained fragment, independent of canvas scaling.
    start = document.index('<div class="inspector">')
    return ET.fromstring(document[start:document.index('<script', start)].strip())


def test_picker_exposes_all_steps_and_direct_connections(inspector):
    """The approved history view starts at Sample staging and separates type from name."""
    labels = {node['id']: node['label'] for node in NODES}
    picker = inspector.find('.//select')
    assert inspector.find(f".//label[@for='{picker.get('id')}']").text == 'Step'
    options = picker.findall('option')[1:]
    assert len(options) == len(labels) == 8
    assert {o.get('value'): o.text for o in options} == labels
    assert [o.text for o in options if 'selected' in o.attrib] == ['Sample staging']
    for node in NODES:
        step = node['id']
        details = inspector.find(f"template[@id='details-{step}']")
        assert details.find('.//code').text == node['rule']
        for side, expected in (
            ('Before', [labels[a] for a, b in EDGES if b == step]),
            ('After', [labels[b] for a, b in EDGES if a == step]),
        ):
            items = details.findall(f".//ul[@aria-label='{side}']/li")
            assert [item.text for item in items] == (expected or ['None'])


def test_mhc_and_endpoint_examples(inspector):
    """The approved MHC example and empty endpoint sides must survive graph edits."""
    def names(step, side):
        path = f"template[@id='details-{step}']//ul[@aria-label='{side}']/li"
        return [item.text for item in inspector.findall(path)]

    assert inspector.find("template[@id='details-mhc']//code").text == 'run_mhcflurry'
    assert names('mhc', 'Before') == ['Peptides', 'HLA genotype']
    assert names('mhc', 'After') == ['Report artifacts']
    assert names('samples', 'Before') == ['None']
    assert names('report', 'After') == ['None']


def test_show_all_template_has_no_step_details(inspector):
    """The requested reset needs a total and no stale rule in its atomic status."""
    reset = inspector.find("template[@id='details-']")
    assert ''.join(reset.itertext()).strip() == 'All 8 steps shown. No step selected.'
    assert inspector.find('.//option').get('value') == ''
    assert inspector.find("div[@role='status']").get('aria-atomic') == 'true'
