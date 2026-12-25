FROM mambaorg/micromamba:2.0.5
LABEL org.opencontainers.image.title="cellsnake" \
      org.opencontainers.image.version="2.1.0.dev0" \
      org.opencontainers.image.licenses="MIT"
ARG TARGETARCH
COPY --chown=$MAMBA_USER:$MAMBA_USER locks/linux-64.txt locks/linux-aarch64.txt /tmp/
RUN case "${TARGETARCH:-$(uname -m)}" in \
        amd64|x86_64) lock=linux-64 ;; \
        arm64|aarch64) lock=linux-aarch64 ;; \
        *) echo "cellsnake requires linux/amd64 or linux/arm64" >&2; exit 1 ;; \
    esac && \
    micromamba install -y -n base --file "/tmp/$lock.txt" && \
    micromamba clean --all --yes
COPY --chown=$MAMBA_USER:$MAMBA_USER bin/ /opt/cellsnake/bin/
COPY --chown=$MAMBA_USER:$MAMBA_USER cellsnake/ /opt/cellsnake/cellsnake/
COPY --chown=$MAMBA_USER:$MAMBA_USER LICENSE /opt/cellsnake/LICENSE
ENV PATH="/opt/cellsnake/bin:${PATH}"
ARG MAMBA_DOCKERFILE_ACTIVATE=1
RUN chmod +x /opt/cellsnake/bin/cellsnake && cellsnake doctor
WORKDIR /tmp
CMD ["cellsnake", "--help"]
