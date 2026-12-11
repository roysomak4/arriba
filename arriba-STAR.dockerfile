# Image with static binaries of STAR (built from https://github.com/roysomak4/STAR), Arriba (built with jemalloc)
# and samtools, on Alpine Linux with bash and GNU gzip.
#
# Build from the root of the Arriba repository (Arriba is compiled from the checked-out source):
#   docker build -f arriba-STAR.dockerfile -t arriba-star .
#
# Options (--build-arg):
#   STAR_REF   commit, tag or branch of the STAR fork to build (default: pinned commit below)
#   STAR_SIMD  SIMD flags for STAR. Default: -mavx2 on x86_64 (STAR's default, needs a CPU with AVX2),
#              none on aarch64. Use STAR_SIMD=-msse4.2 for older x86_64 CPUs.
#   SAMTOOLS_VERSION, SAMTOOLS_SHA256  samtools release to build (default: 1.25, same htslib version as Arriba)
#   BUILD_IMAGE    image with the compilers (default: ubuntu:24.04)
#   RUNTIME_IMAGE  image of the final stage (default: alpine:3.25). All binaries are static, so any Linux image
#                  of the same architecture works that has a shell (for pipes) and zcat.
#   APK_PROTOCOL   protocol of the Alpine package repositories (default: http). apk verifies the signatures of the
#                  package index and the checksums of all packages, so http is safe; https fails on networks with a
#                  TLS-intercepting proxy, because the image does not trust the proxy's certificate.
#
# Example (STAR streams uncompressed BAM to Arriba, see documentation/03-Workflow.md):
#   docker run --rm -v /path/to/refs:/references:ro -v /path/to/fastqs:/fastqs:ro -v "$PWD":/output arriba-star \
#     bash -c 'STAR --runThreadN 16 --genomeDir /references/STAR_index ... --outStd BAM_Unsorted --outBAMcompression 0 ... |
#              arriba -@ 8 -x /dev/stdin -o /output/fusions.tsv -w /output/report.html -a ... -g ... -b ... -k ... -t ... -p ...'

ARG BUILD_IMAGE=ubuntu:24.04
ARG RUNTIME_IMAGE=alpine:3.25

############################################################
FROM ${BUILD_IMAGE} AS build

RUN export DEBIAN_FRONTEND=noninteractive && \
	apt-get update -y && \
	apt-get install -y --no-install-recommends build-essential bzip2 ca-certificates git wget xxd \
		zlib1g-dev libbz2-dev liblzma-dev libdeflate-dev && \
	rm -rf /var/lib/apt/lists/*

# STAR: static binary from the fork
ARG STAR_REPO=https://github.com/roysomak4/STAR.git
ARG STAR_REF=e3d23ca92798eeb7d066202fe082b651f7503094
ARG STAR_SIMD=auto
RUN git clone "$STAR_REPO" /build/STAR && \
	cd /build/STAR && git checkout --quiet "$STAR_REF" && \
	cd source && \
	if [ "$STAR_SIMD" = auto ]; then \
		case "$(uname -m)" in x86_64) SIMD=-mavx2 ;; *) SIMD= ;; esac; \
	else SIMD="$STAR_SIMD"; fi && \
	make -j"$(nproc)" STARstatic CXXFLAGS_SIMD="$SIMD" && \
	install -D -m 755 STAR /out/STAR # the target STARstatic writes the binary STAR

# Arriba: fully static binary with jemalloc, from the build context
# (the Makefile downloads the libraries and verifies their SHA-256 checksums and links them statically;
# LDFLAGS=-static also links libstdc++ and glibc statically, so the binary runs on any Linux of the same architecture)
COPY Makefile /build/arriba/
COPY source /build/arriba/source
COPY viewer /build/arriba/viewer
RUN cd /build/arriba && \
	rm -f source/*.o source/viewer_template.cpp arriba && \
	make -j"$(nproc)" ALLOCATOR=jemalloc LDFLAGS=-static && \
	install -D -m 755 arriba /out/arriba

# samtools: static binary with the bundled htslib. Features that need shared libraries or are not needed in a
# pipeline are left out: curses (samtools tview) and remote file access via libcurl, S3, GCS and plugins.
# CRAM support with bzip2/lzma and libdeflate is kept (linked statically).
ARG SAMTOOLS_VERSION=1.25
ARG SAMTOOLS_SHA256=8bbd2b3cb447953149a74ab0b00e3ec4e88a789a27b8373a31fa6b5b2dee02b1
RUN cd /build && \
	wget -q "https://github.com/samtools/samtools/releases/download/$SAMTOOLS_VERSION/samtools-$SAMTOOLS_VERSION.tar.bz2" && \
	echo "$SAMTOOLS_SHA256  samtools-$SAMTOOLS_VERSION.tar.bz2" | sha256sum -c - && \
	tar -xjf "samtools-$SAMTOOLS_VERSION.tar.bz2" && \
	cd "samtools-$SAMTOOLS_VERSION" && \
	./configure --without-curses --disable-libcurl --disable-gcs --disable-s3 --disable-plugins --with-libdeflate LDFLAGS=-static && \
	make -j"$(nproc)" && \
	install -D -m 755 samtools /out/samtools

# fail the build if a binary is not static or does not start
RUN for b in /out/STAR /out/arriba /out/samtools; do \
		if ldd "$b" >/dev/null 2>&1; then echo "$b is not statically linked" >&2; exit 1; fi; \
	done && \
	/out/STAR --version && \
	/out/arriba -h | head -n 3 && \
	/out/samtools --version | head -n 2

############################################################
FROM ${RUNTIME_IMAGE}

ARG STAR_REF=e3d23ca92798eeb7d066202fe082b651f7503094
ARG SAMTOOLS_VERSION=1.25
LABEL org.opencontainers.image.title="Arriba + STAR" \
      org.opencontainers.image.description="Static STAR (roysomak4/STAR fork), Arriba (jemalloc) and samtools" \
      org.opencontainers.image.source="https://github.com/roysomak4/arriba" \
      star.source="https://github.com/roysomak4/STAR" \
      star.ref="${STAR_REF}" \
      samtools.version="${SAMTOOLS_VERSION}"

# bash for pipelines, GNU gzip for zcat (STAR --readFilesCommand zcat): about twice as fast as BusyBox's zcat
ARG APK_PROTOCOL=http
RUN sed -i "s|^https\?://|$APK_PROTOCOL://|" /etc/apk/repositories && \
	apk add --no-cache bash gzip

# all three binaries are static and need no libraries
COPY --from=build /out/STAR /out/arriba /out/samtools /usr/local/bin/

WORKDIR /output
CMD ["arriba", "-h"]
