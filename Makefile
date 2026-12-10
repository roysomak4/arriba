# input directories
SOURCE := source
STATIC_LIBS := $(shell mkdir -p libraries && echo libraries)

# compiler flags
CXXFLAGS := -Wall -Wno-parentheses -pthread -std=c++0x -O2 -U_FORTIFY_SOURCE -D_FORTIFY_SOURCE=2 -fstack-protector-strong

# optionally replace the memory allocator of glibc with jemalloc, which makes Arriba faster: make ALLOCATOR=jemalloc
ifeq ($(ALLOCATOR),jemalloc)
ALLOCATOR_A := $(STATIC_LIBS)/libjemalloc.a
ALLOCATOR_SO := -ljemalloc
endif

# make a statically linked binary by default and a dynamically linked one for bioconda
all:
	$(MAKE) LIBS_A="$(STATIC_LIBS)/libhts.a $(STATIC_LIBS)/libdeflate.a $(STATIC_LIBS)/libz.a $(STATIC_LIBS)/libbz2.a $(STATIC_LIBS)/liblzma.a $(ALLOCATOR_A)" arriba
bioconda:
	$(MAKE) LIBS_SO="$(ALLOCATOR_SO) -ldl -lhts -ldeflate -lz -lbz2 -llzma -lm" arriba

# make arriba executable
arriba: $(SOURCE)/arriba.cpp $(SOURCE)/annotation.o $(SOURCE)/assembly.o $(SOURCE)/options.o $(SOURCE)/read_chimeric_alignments.o $(SOURCE)/filter_duplicates.o $(SOURCE)/filter_uninteresting_contigs.o $(SOURCE)/filter_viral_contigs.o $(SOURCE)/filter_top_expressed_viral_contigs.o $(SOURCE)/filter_low_coverage_viral_contigs.o $(SOURCE)/filter_inconsistently_clipped.o $(SOURCE)/filter_homopolymer.o $(SOURCE)/read_stats.o $(SOURCE)/fusions.o $(SOURCE)/filter_proximal_read_through.o $(SOURCE)/filter_same_gene.o $(SOURCE)/filter_small_insert_size.o $(SOURCE)/filter_long_gap.o $(SOURCE)/filter_hairpin.o $(SOURCE)/filter_multimappers.o $(SOURCE)/filter_mismatches.o $(SOURCE)/filter_low_entropy.o $(SOURCE)/filter_relative_support.o $(SOURCE)/filter_both_intronic.o $(SOURCE)/filter_non_coding_neighbors.o $(SOURCE)/filter_intragenic_both_exonic.o $(SOURCE)/recover_internal_tandem_duplication.o $(SOURCE)/filter_min_support.o $(SOURCE)/recover_known_fusions.o $(SOURCE)/recover_both_spliced.o $(SOURCE)/filter_blacklisted_ranges.o $(SOURCE)/filter_end_to_end.o $(SOURCE)/filter_in_vitro.o $(SOURCE)/merge_adjacent_fusions.o $(SOURCE)/select_best.o $(SOURCE)/filter_marginal_read_through.o $(SOURCE)/filter_short_anchor.o $(SOURCE)/filter_no_coverage.o $(SOURCE)/filter_homologs.o $(SOURCE)/filter_mismappers.o $(SOURCE)/recover_many_spliced.o $(SOURCE)/filter_genomic_support.o $(SOURCE)/recover_isoforms.o $(SOURCE)/annotate_tags.o $(SOURCE)/annotate_protein_domains.o $(SOURCE)/output_fusions.o $(SOURCE)/output_viewer.o $(SOURCE)/viewer_template.o $(SOURCE)/read_compressed_file.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) -I$(SOURCE) -I$(STATIC_LIBS)/htslib -I$(STATIC_LIBS)/tsl -o arriba $^ $(LDFLAGS) $(LIBS_A) $(LIBS_SO)
%.o: %.cpp $(wildcard $(SOURCE)/*.hpp) $(LIBS_A) $(STATIC_LIBS)/tsl/htrie_map.h
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) -I$(STATIC_LIBS)/htslib -I$(STATIC_LIBS)/tsl -o $@ $<

# compile the fusion viewer template into the binary
$(SOURCE)/viewer_template.cpp: viewer/fusion_viewer.html
	{ echo '// generated from viewer/fusion_viewer.html by the Makefile, do not edit'; \
	  echo 'extern const char* const VIEWER_TEMPLATE;'; \
	  printf 'const char* const VIEWER_TEMPLATE = R"ARRIBA_VIEWER('; cat $<; echo ')ARRIBA_VIEWER";'; } > $@

# download and compile dependencies for a static build
# FETCH downloads a file into $(STATIC_LIBS) with TLS verification and aborts if its SHA-256 checksum does not match
WGET := $(shell (which wget && echo "-q -O") || (which curl && echo "-fsSL -o"))
SHA256SUM := $(shell (which sha256sum >/dev/null 2>&1 && echo sha256sum) || echo "shasum -a 256")
FETCH = $(WGET) $(STATIC_LIBS)/$(notdir $(1)) '$(1)' && \
	{ test "$$($(SHA256SUM) $(STATIC_LIBS)/$(notdir $(1)) | cut -d' ' -f1)" = '$(2)' || { echo "checksum mismatch: $(1)" >&2; exit 1; }; }
$(STATIC_LIBS)/tsl/htrie_map.h:
	$(call FETCH,https://github.com/Tessil/hat-trie/archive/v0.6.0.tar.gz,f3793fd46f07bdf3de67d719b602c84f66121d81aa02d9e6d53de03ae3444c80) && \
	tar -xzf $(STATIC_LIBS)/v0.6.0.tar.gz -C $(STATIC_LIBS) && \
	cp -r $(STATIC_LIBS)/hat-trie-*/include/tsl $(STATIC_LIBS)
$(STATIC_LIBS)/libdeflate.a:
	$(call FETCH,https://github.com/ebiggers/libdeflate/archive/v1.24.tar.gz,ad8d3723d0065c4723ab738be9723f2ff1cb0f1571e8bfcf0301ff9661f475e8) && \
	tar -xzf $(STATIC_LIBS)/v1.24.tar.gz -C $(STATIC_LIBS) && \
	cd $(STATIC_LIBS)/libdeflate-*/ && for f in lib/*.c lib/*/*.c; do $(CC) -O2 -Ilib -c $$f -o `echo $$f | tr / _`.o || exit 1; done && $(AR) rcs libdeflate.a *.o && cp libdeflate.a libdeflate.h ..
$(STATIC_LIBS)/libz.a:
	$(call FETCH,https://zlib.net/fossils/zlib-1.3.1.tar.gz,9a93b2b7dfdac77ceba5a558a580e74667dd6fede4585b91eefb60f03b72df23) && \
	tar -xzf $(STATIC_LIBS)/zlib-1.3.1.tar.gz -C $(STATIC_LIBS) && \
	cd $(STATIC_LIBS)/zlib-*/ && ./configure && $(MAKE) libz.a && cp zlib.h zconf.h libz.a ..
$(STATIC_LIBS)/libbz2.a:
	$(call FETCH,https://sourceware.org/pub/bzip2/bzip2-1.0.8.tar.gz,ab5a03176ee106d3f0fa90e381da478ddae405918153cca248e682cd0c4a2269) && \
	tar -xzf $(STATIC_LIBS)/bzip2-1.0.8.tar.gz -C $(STATIC_LIBS) && \
	cd $(STATIC_LIBS)/bzip2-*/ && $(MAKE) libbz2.a bzip2 && cp libbz2.a bzlib.h ..
$(STATIC_LIBS)/liblzma.a:
	$(call FETCH,https://github.com/tukaani-project/xz/releases/download/v5.8.1/xz-5.8.1.tar.gz,507825b599356c10dca1cd720c9d0d0c9d5400b9de300af00e4d1ea150795543) && \
	tar -xzf $(STATIC_LIBS)/xz-5.8.1.tar.gz -C $(STATIC_LIBS) && \
	cd $(STATIC_LIBS)/xz-*/ && ./configure && $(MAKE) && cp -r src/liblzma/.libs/liblzma.a src/liblzma/api/lzma src/liblzma/api/lzma.h ..
$(STATIC_LIBS)/libhts.a: $(STATIC_LIBS)/libdeflate.a $(STATIC_LIBS)/libz.a $(STATIC_LIBS)/libbz2.a $(STATIC_LIBS)/liblzma.a
	$(call FETCH,https://github.com/samtools/htslib/releases/download/1.25/htslib-1.25.tar.bz2,158c271e4e2986bb2dd11283b640edc10c56695b293df77a109ce99480303730) && \
	$(STATIC_LIBS)/bzip2-*/bzip2 -d -c $(STATIC_LIBS)/htslib-1.25.tar.bz2 | tar -xf - -C $(STATIC_LIBS) && \
	cd $(STATIC_LIBS)/htslib-*/ && $(MAKE) config.h && sed -i -e 's/CURL/DEFLATE/' config.h && $(MAKE) NONCONFIGURE_OBJS="" CPPFLAGS="$(CPPFLAGS) -I.." libhts.a && cp -r libhts.a htslib ..
# the page size is fixed at 64 KiB, so that the binary also runs on aarch64 systems with 64 KiB pages (it works with 4 KiB pages, too)
$(STATIC_LIBS)/libjemalloc.a: $(STATIC_LIBS)/libbz2.a
	$(call FETCH,https://github.com/jemalloc/jemalloc/releases/download/5.3.0/jemalloc-5.3.0.tar.bz2,2db82d1e7119df3e71b7640219b6dfe84789bc0537983c3b7ac4f7189aecfeaa) && \
	$(STATIC_LIBS)/bzip2-*/bzip2 -d -c $(STATIC_LIBS)/jemalloc-5.3.0.tar.bz2 | tar -xf - -C $(STATIC_LIBS) && \
	cd $(STATIC_LIBS)/jemalloc-5.3.0/ && ./configure --disable-cxx --disable-stats --with-lg-page=16 && $(MAKE) build_lib_static && cp lib/libjemalloc.a ..

# cleanup routine
clean:
	rm -rf $(SOURCE)/*.o $(SOURCE)/viewer_template.cpp arriba $(STATIC_LIBS)

