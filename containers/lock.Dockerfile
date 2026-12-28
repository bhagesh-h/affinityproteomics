#
# Makes an image again from the exact list of its packages (containers/locks), to test that this is still possible.
# These images are not published. The published ones come from Seqera Containers and never change.
# Build from the repository root, for example:
#   docker build -f containers/lock.Dockerfile --build-arg LOCK=containers/locks/<name>.txt -t rebuilt .
#
FROM mambaorg/micromamba:2.10.0-ubuntu24.04

ARG LOCK
COPY --chown=$MAMBA_USER:$MAMBA_USER ${LOCK} /tmp/lock.txt
RUN micromamba install --yes --name base --file /tmp/lock.txt \
 && micromamba clean --all --yes \
 && rm /tmp/lock.txt

ENV PATH=/opt/conda/bin:$PATH
