FROM ghcr.io/prefix-dev/pixi:0.85.0@sha256:ca499ee4b996de4b22d1a6a269d2093a310f9bd0a1806cc73ba1086ebc097ff6 AS build

RUN apt-get update && apt-get install -y --no-install-recommends git \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /app
COPY pixi.toml pixi.lock ./
# Keep the dependency layer reusable when source files change.
RUN pixi install --locked -e container --skip edrixs
COPY . .
# Check the lock against the complete source and install a non-editable EDRIXS.
RUN pixi lock --check --offline \
    && /app/.pixi/envs/container/bin/python -m pip install --no-deps . \
    && pixi shell-hook --as-is -e container -s bash > /tmp/activation \
    && printf '#!/bin/bash\nset -e\n' > /tmp/entrypoint \
    && cat /tmp/activation >> /tmp/entrypoint \
    && printf '\nexec "$@"\n' >> /tmp/entrypoint

FROM ubuntu:24.04@sha256:562111b88caa79c71391c0c4d3c2114a7d5c35915c20561fd893cb1e07929e6b AS app
RUN useradd --create-home --shell /bin/bash mambauser
COPY --from=build /app/.pixi/envs/container /app/.pixi/envs/container
COPY --from=build --chmod=0755 /tmp/entrypoint /usr/local/bin/edrixs-entrypoint
COPY --from=build --chown=mambauser:mambauser /app/examples /home/mambauser/examples
# Keep the environment usable without the entrypoint (docker exec, Dev
# Containers, and RUN steps in images built FROM this one).
ENV CONDA_PREFIX=/app/.pixi/envs/container \
    PATH=/app/.pixi/envs/container/bin:$PATH \
    OMPI_MCA_smsc=^cma
USER mambauser
WORKDIR /home/mambauser
ENTRYPOINT ["/usr/local/bin/edrixs-entrypoint"]
CMD ["ipython"]
