# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only
"""broker/jfjoch_api.yaml, the definition of the interface, as the tests need it."""

import yaml

from harness import SOURCE

API = yaml.safe_load((SOURCE / "broker/jfjoch_api.yaml").read_text())
OPERATIONS = {(method.upper(), path): operation for path, methods in API["paths"].items()
              for method, operation in methods.items()}


def resolve(schema):
    while "$ref" in schema:
        schema = API["components"]["schemas"][schema["$ref"].split("/")[-1]]
    return schema


def json_schema(operation):
    """The schema of the request body, None for an operation without one or with binary data."""
    content = operation.get("requestBody", {}).get("content", {})
    return resolve(content["application/json"]["schema"]) if "application/json" in content else None


JSON_REQUESTS = {key: json_schema(operation) for key, operation in OPERATIONS.items() if json_schema(operation)}
