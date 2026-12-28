#
# Image for NPX_CLOCKS with the weights of all aging clocks, so that a run needs no download.
#
# Two of the clocks (organage_olink, organage_olink_mortality) may only be used and passed on for
# academic and non-commercial purposes. The licence texts and the publications are in /opt/aging_clocks/licences.
# The weights are only found by the same version of bin/npx_clocks.py and assets/aging_clocks.yml.
# After a change of one of them the module downloads the weights, until the image is built again.
# Build from the repository root:
#   docker buildx build -t bhagesh/affinityproteomics-agingclocks:<tag> -f containers/agingclocks/Dockerfile .
# Without buildx, Docker gives the layers of ADD and COPY a type that Apptainer refuses. This was the fault of 1.0.0,
# and 1.0.1 has the same contents with the right type. Check it with containers/start_images.sh apptainer
# Then push it under a new tag and write its digest into modules/local/npx/clocks/main.nf
#
FROM community.wave.seqera.io/library/openpyxl_pandas_procps-ng_pyarrow_pruned@sha256:f58e0d0593daa193e120252133d73b6d3789563bc7693c240783ee9678bbdfdf

ADD --checksum=sha256:6fdd2f35a1342fa2fe0096dba5d50a9790403178955943c93afc8f369c1d378a https://raw.githubusercontent.com/ludgergoeminne/organAging/5147b0301ec7f4abdb10ef650d04f47454ddc8fd/LICENSE /opt/aging_clocks/licences/organage_olink.txt
ADD --checksum=sha256:3549c6fd330182169ffca3945e1cbc87485bd8fb1500ef5cd50889a70a039def https://raw.githubusercontent.com/kaiyong821/OrganAgeRpackage/685a520adabb69f226dbb84d6d20964d137601da/LICENSE /opt/aging_clocks/licences/organage_somascan.txt
ADD --checksum=sha256:9fc669e7eced781a8d0ad4dbb6d8b2e6065c64eda94e52b5a261c9b5be66a6b7 https://raw.githubusercontent.com/hamiltonoh/organage/59303fd0dccc191be1ff34bf0bbf5efd8b90387a/LICENSE /opt/aging_clocks/licences/organage_somascan_factors.txt

COPY bin/npx_clocks.py bin/npx_common.py assets/aging_clocks.yml /tmp/build/
RUN cd /tmp/build \
 && python3 npx_clocks.py --sources aging_clocks.yml --clocks all --accept_noncommercial --store /opt/aging_clocks \
 && mv aging_clocks_sources.tsv /opt/aging_clocks/licences/sources.tsv \
 && chmod -R a+rX /opt/aging_clocks \
 && rm -rf /tmp/build

ENV AGING_CLOCKS=/opt/aging_clocks

LABEL org.opencontainers.image.source="https://github.com/bhagesh-h/affinityproteomics" \
      org.opencontainers.image.description="Python with pandas, and the weights of published aging clocks. Two clocks are for non-commercial use only, see /opt/aging_clocks/licences"
