FROM mambaorg/micromamba:2.0.5
LABEL org.opencontainers.image.title="CellSnake" \
      org.opencontainers.image.version="2.0.0rc2" \
      org.opencontainers.image.licenses="MIT"
COPY --chown=$MAMBA_USER:$MAMBA_USER locks/linux-64.txt /tmp/core.lock
RUN micromamba install -y -n base --file /tmp/core.lock && micromamba clean --all --yes
COPY --chown=$MAMBA_USER:$MAMBA_USER bin/ /opt/cellsnake/bin/
COPY --chown=$MAMBA_USER:$MAMBA_USER cellsnake/ /opt/cellsnake/cellsnake/
COPY --chown=$MAMBA_USER:$MAMBA_USER LICENSE /opt/cellsnake/LICENSE
ENV PATH="/opt/cellsnake/bin:${PATH}"
ARG MAMBA_DOCKERFILE_ACTIVATE=1
RUN chmod +x /opt/cellsnake/bin/cellsnake && cellsnake doctor
WORKDIR /tmp
CMD ["cellsnake", "--help"]
