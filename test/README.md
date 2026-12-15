# Bifrost tests

For environment setup and test commands, see the [contributing guide](../CONTRIBUTING.md).

[The Julia test runner](runtests.jl) lists the tests in the main suite, including the
[numerical drift checks](drift/) against stored results. Package extensions have
[a separate Julia runner](ext/runtests.jl). The [Python API tests](test_python_api.py)
run with pytest.

The [benchmarks](benchmark/README.md) measure solver performance. The
[human-review guide](human/README.md) explains how to run the visual checks and the
notebooks that accompany the [published reference data](reference-data/papers/).
