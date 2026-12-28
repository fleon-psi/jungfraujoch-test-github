# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only
"""Runs last: which operations of broker/jfjoch_api.yaml the other tests have called, and what was answered."""

import pytest

import harness
from api_definition import OPERATIONS

# Operations that never gave a good answer in these tests, each with the reason.
NOT_COVERED = {
    ("GET", "/rugnux/model.cif"): "needs a live analysis that ends with a structure: real images and a GPU",
    ("GET", "/rugnux/map.ccp4"): "needs a live analysis that ends with a structure: real images and a GPU",
}

# Answers that the definition does not mention. To be added there, or not to be given.
UNDOCUMENTED = {
    ("PUT", "/config/internal_generator_image"): [500],
    ("PUT", "/config/internal_generator_image.tiff"): [500],
}


@pytest.fixture(scope="module")
def answers():
    seen = {operation: set() for operation in OPERATIONS}
    for method, path, status in harness.requests_made:
        if (method, path) in seen:
            seen[method, path].add(status)
    return seen


@pytest.fixture(autouse=True)
def whole_suite(request):
    """The tests of this file make no sense after a part of the others."""
    if request.config.option.keyword or request.config.option.file_or_dir or request.config.option.markexpr:
        pytest.skip("only part of the tests was run")


def test_every_operation_is_called(answers, record_property, capsys):
    good = {operation for operation, codes in answers.items() if any(code < 300 for code in codes)}
    lines = [f"{method:6} {path:40} {' '.join(map(str, sorted(answers[method, path])))}" for method, path in OPERATIONS]
    with capsys.disabled():
        print(f"\n{len(good)} of {len(OPERATIONS)} operations gave a good answer; all answers seen:", *lines, sep="\n")
    record_property("operations", f"{len(good)}/{len(OPERATIONS)}")
    assert OPERATIONS.keys() - good == NOT_COVERED.keys()


def test_every_answer_is_defined(answers):
    undefined = {operation: sorted(codes - {int(code) for code in OPERATIONS[operation]["responses"]})
                 for operation, codes in answers.items()}
    assert {operation: codes for operation, codes in undefined.items() if codes} == UNDOCUMENTED
