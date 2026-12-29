FROM debian:bookworm

ENV DEBIAN_FRONTEND=noninteractive
ENV CMAKE_BUILD_PARALLEL_LEVEL=1

RUN apt-get update && apt-get install -y --no-install-recommends \
      build-essential \
      ca-certificates \
      cmake \
      git \
      libboost-all-dev \
      libeigen3-dev \
      libomp-dev \
      nlohmann-json3-dev \
      python3-dev \
      python3-venv \
      swig \
    && rm -rf /var/lib/apt/lists/*

RUN python3 -m venv /opt/medpython-venv
ENV PATH="/opt/medpython-venv/bin:${PATH}"

COPY . /src
WORKDIR /src/Internal/MedPyExport/generate_binding

RUN python -m pip install --no-cache-dir .
RUN python -c "import med; print('medpython import successful')"
