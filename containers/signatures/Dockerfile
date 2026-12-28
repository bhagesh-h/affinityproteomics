#
# Image for NPX_SIGNATURES with CytoSig and CollecTRI, so that a run needs no download.
# PROGENy is in the R package progeny (Apache-2.0), which is part of the base image.
#
# CytoSig is under GPL-3.0 and CollecTRI under CC BY 4.0. Both files are not changed.
# The licences and the sources are in /opt/activity_signatures/licences.
# The name of each file is its checksum in assets/activity_sources.yml.
# After a change of a checksum the module downloads the file, until the image is built again.
# Build from the repository root:
#   docker buildx build -t bhagesh/affinityproteomics-signatures:<tag> -f containers/signatures/Dockerfile .
# Without buildx, Docker gives the layers of ADD and COPY a type that Apptainer refuses. This was the fault of 1.0.0,
# and 1.0.1 has the same contents with the right type. Check it with containers/start_images.sh apptainer
# Then push it under a new tag and write its digest into modules/local/npx/signatures/main.nf
#
FROM community.wave.seqera.io/library/bioconductor-decoupler_bioconductor-progeny_procps-ng_r-arrow_pruned@sha256:ce45a667c77ba897ad9b6ac8a1f82b94f5f3fb8f1df7e6fc6c1904df1fb1b98e

ADD --checksum=sha256:60a3152afe429a7dbb41fa0597ab9730141ce858af16a35f7063e64bfc239bde https://raw.githubusercontent.com/data2intelligence/CytoSig/ce53cc7f496f996dc0f759652e21afcd0f20bb8e/CytoSig/signature.centroid /opt/activity_signatures/60a3152afe429a7dbb41fa0597ab9730141ce858af16a35f7063e64bfc239bde
ADD --checksum=sha256:4473c9189dd53dacc80297709ad1452dda1086a1cc2185f9a56146c261668701 https://zenodo.org/api/records/8192729/files/CollecTRI_regulons.csv/content /opt/activity_signatures/4473c9189dd53dacc80297709ad1452dda1086a1cc2185f9a56146c261668701
ADD --checksum=sha256:a7c32e17ea0701c9ecac5ac8b4b5c91969b810a2c2b9edd8978106886cb931f7 https://raw.githubusercontent.com/data2intelligence/CytoSig/ce53cc7f496f996dc0f759652e21afcd0f20bb8e/LICENSE /opt/activity_signatures/licences/cytosig.txt

COPY assets/activity_sources.yml /opt/activity_signatures/licences/sources.yml
RUN cp "$(Rscript -e 'cat(R.home("share"))')/licenses/GPL-3" /opt/activity_signatures/licences/GPL-3.txt \
 && echo 'CollecTRI, https://doi.org/10.1093/nar/gkad841, https://doi.org/10.5281/zenodo.8192729, CC BY 4.0, https://creativecommons.org/licenses/by/4.0/. The file is not changed.' > /opt/activity_signatures/licences/collectri.txt \
 && chmod -R a+rX /opt/activity_signatures

ENV ACTIVITY_SIGNATURES=/opt/activity_signatures

LABEL org.opencontainers.image.source="https://github.com/bhagesh-h/affinityproteomics" \
      org.opencontainers.image.description="decoupleR and PROGENy, with the signatures of CytoSig (GPL-3.0) and the regulons of CollecTRI (CC BY 4.0). Licences in /opt/activity_signatures/licences"
