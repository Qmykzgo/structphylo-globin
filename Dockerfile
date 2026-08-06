# structphylo-globin
# Environment/infrastructure only - the pipeline logic itself (workflow/) is
# intentionally left for you to write; see docs/decisions.md.

FROM condaforge/miniforge3:latest

LABEL project="structphylo-globin"
LABEL description="Structure-vs-sequence phylogenetics toolchain for the globin superfamily"

# xvfb + Qt: ete3's tree.render() needs a display even when .show() is never
# called - a known pain point in containers. See docs/decisions.md.
RUN apt-get update && apt-get install -y --no-install-recommends \
      xvfb \
      libqt5svg5 \
      python3-pyqt5 \
      python3-pyqt5.qtsvg \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /project
COPY envs/environment.yml /project/envs/environment.yml

RUN mamba env create -f /project/envs/environment.yml \
    && mamba clean -afy

SHELL ["mamba", "run", "-n", "structphylo-globin", "/bin/bash", "-c"]
ENV PATH=/opt/conda/envs/structphylo-globin/bin:$PATH

ENTRYPOINT ["xvfb-run", "-a"]
CMD ["/bin/bash"]
