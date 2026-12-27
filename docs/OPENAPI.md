# OpenAPI
## OpenAPI specs

See document with detailed [OpenAPI specs](OPENAPI_SPECS.rst). The spec declares one security
scheme, `bearerAuth`, on the endpoints that expose the current dataset; it applies only while the
dataset was started with `tokens` (see [Security](SECURITY.md)).

## Python client
Jungfraujoch is controlled with HTTP/REST interface defined with an OpenAPI specification.
For convenience, we provide a Python client as the [jfjoch-client](https://pypi.org/project/jfjoch-client/) PyPI package.
To install the client you can use `pip` tool:
```
pip install jfjoch-client
```
See [API reference from the OpenAPI generator](python_client/README.md). The same API is also
generated as an asyncio client, `jfjoch-client-async`; see [Python client](PYTHON_CLIENT.md#asyncio-client).