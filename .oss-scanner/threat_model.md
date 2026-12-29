# Threat model

## What this project does and where untrusted input enters

MedPython is a Python interface to native C++ libraries for processing
electronic medical record (EMR) time-series data and training or applying
machine-learning models. Treat input data, repository files, model files,
configuration files, and serialized objects supplied by users as untrusted.
The project is intended to process sensitive health data, but scanner builds
and tests must use synthetic or public data only; never include protected
health information or credentials.

## Components that matter most / least

All first-party code is in scope, including the Python bindings, native C++
libraries, input parsers, serialization, and model-loading paths. Vendored
third-party dependencies are not maintained by this project, but report
vulnerabilities in them when they are reachable through MedPython.

## How to exercise it

The scanner Dockerfile builds and installs the Python package from source and
checks that the `med` module imports. `tests/` contains the repository's
available test drivers; test data used for security analysis should remain
synthetic or public.

## How you rate severity

Rate findings by demonstrated impact and exploitability in a realistic
deployment. Memory-safety issues reachable from untrusted input, arbitrary
code execution, and unauthorized access to sensitive health data warrant high
or critical severity as appropriate. Denial of service, data corruption, and
information disclosure should be rated according to their practical impact;
do not treat all input-validation failures as high severity without a
demonstrated consequence.

## Anything to leave alone

Do not use or disclose real patient data, protected health information,
credentials, or private deployment artifacts. Findings based only on
synthetic/public data are in scope.
