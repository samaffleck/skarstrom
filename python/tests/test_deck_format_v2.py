"""The version 2 deck file (in preparation) of every bundled deck validates against the engine's schema
(jsonschema, draft 4), and the committed copy of the schema is the engine's."""

import json
import pathlib

import pytest

import skarstrom as sk
from skarstrom import _core

DECKS = [pytest.param(e, id=e.name) for e in sk.examples.ALL]
SCHEMA = pathlib.Path(__file__).resolve().parents[2] / "docs" / "schema" / "deck-v2.json"

jsonschema = pytest.importorskip("jsonschema")


@pytest.fixture(scope="module")
def validator():
    schema = json.loads(_core.deck_file_schema())
    jsonschema.Draft4Validator.check_schema(schema)
    return jsonschema.Draft4Validator(schema)


@pytest.mark.parametrize("example", DECKS)
def test_v2_deck_validates_against_the_schema(example, validator):
    text = example.load()._sim.deck_file_v2()
    doc = json.loads(text)
    errors = sorted(validator.iter_errors(doc), key=lambda e: list(e.absolute_path))
    assert not errors, "\n".join(f"{list(e.absolute_path)}: {e.message[:200]}" for e in errors[:10])
    assert doc["format"] == "skarstrom-deck" and doc["format_version"] == 2


@pytest.mark.parametrize("example", DECKS[:3])
def test_v2_deck_is_text_only(example):
    # Every registry value is text; numbers appear only in id lists and measured data.
    doc = json.loads(example.load()._sim.deck_file_v2())

    def walk(node, path):
        if isinstance(node, dict):
            for k, v in node.items():
                yield from walk(v, path + [k])
        elif isinstance(node, list):
            for i, v in enumerate(node):
                yield from walk(v, path + [i])
        elif isinstance(node, float):
            yield path

    floats = [p for p in walk(doc, []) if "experimental_data" not in p and "inputs" not in p]
    assert not floats, floats[:5]


def test_committed_schema_is_current():
    if not SCHEMA.exists():
        pytest.skip("not run from a source checkout")
    assert json.loads(SCHEMA.read_text()) == json.loads(_core.deck_file_schema())
