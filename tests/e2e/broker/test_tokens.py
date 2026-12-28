# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only
"""Bearer tokens: a dataset started with tokens is given out only to those who have one."""

import pytest

from api_definition import OPERATIONS
from harness import dataset, known_defect

PROTECTED = [path for (method, path), operation in OPERATIONS.items() if {"bearerAuth": []} in operation.get("security", [])]
PARAMETERS = {"/preview/plot": "?type=bkg_estimate", "/preview/plot.bin": "?type=image_collection_efficiency"}
WITHOUT_ANALYSIS = ["/rugnux/model.cif", "/rugnux/map.ccp4"]  # no live analysis, so nothing to give out
OPEN = ["/status", "/statistics", "/image_buffer/status", "/config/detector", "/config/rugnux", "/version"]


def status(broker, path, token=None):
    headers = {"Authorization": f"Bearer {token}"} if token else {}
    answer = broker.raw("GET", path + PARAMETERS.get(path, ""), **headers)
    if answer.status == 401:
        assert answer.headers["WWW-Authenticate"] == "Bearer"
        assert b"secret-run" not in answer.data
    return answer.status


@pytest.fixture
def protected(broker):
    broker.collect(file_prefix="secret-run", images_per_trigger=1, tokens=["one", "two"])
    return broker


def test_protected_operations(protected):
    assert len(PROTECTED) == 11
    for path in PROTECTED:
        assert status(protected, path) == 401, path
        assert status(protected, path, "wrong") == 401, path
        for token in ("one", "two"):
            assert status(protected, path, token) == (404 if path in WITHOUT_ANALYSIS else 200), path
    for path in OPEN:
        assert status(protected, path) == 200, path

    assert protected.client("one").result_scan_get().file_prefix == "secret-run"
    assert protected.api.statistics_get().measurement is None
    assert b"secret-run" not in protected.raw("GET", "/statistics").data
    with_token = protected.raw("GET", "/statistics", Authorization="Bearer one").json()
    assert with_token["measurement"]["file_prefix"] == "secret-run"


@known_defect("the definition of /statistics does not mention the token, so the generated clients do not send it")
def test_generated_client_gets_the_whole_statistics(protected):
    assert protected.client("one").statistics_get().measurement


def test_dataset_without_tokens_is_open(broker):
    broker.collect(file_prefix="run", images_per_trigger=1)
    for path in PROTECTED:
        for token in (None, "any"):
            assert status(broker, path, token) == (404 if path in WITHOUT_ANALYSIS else 200), path


def test_tokens_last_until_the_next_dataset(protected):
    path = "/statistics/data_collection"
    protected.api.deactivate_post()
    assert protected.raw("POST", "/start", dataset(tokens=["three"]).to_dict()).status == 500
    assert [status(protected, path, token) for token in (None, "one", "three")] == [401, 200, 401]

    protected.initialize()  # forgets the dataset together with its tokens
    assert status(protected, path) == 200
    assert b"secret-run" not in protected.raw("GET", path).data
    assert status(protected, "/result/scan") == 404

    protected.collect(file_prefix="next", images_per_trigger=1, tokens=["three"])
    assert [status(protected, path, token) for token in (None, "one", "three")] == [401, 401, 200]
