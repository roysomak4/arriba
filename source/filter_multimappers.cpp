#include <climits>
#include <cstdlib>
#include <unordered_map>
#include <vector>
#include "common.hpp"
#include "annotation.hpp"
#include "assembly.hpp"
#include "filter_multimappers.hpp"
#include "parallel.hpp"

using namespace std;

bool is_gap_at_splice_site(const position_t position, const direction_t direction, const gene_set_t& genes, const exon_annotation_index_t& exon_annotation_index) {
	for (gene_set_t::const_iterator gene = genes.begin(); gene != genes.end(); ++gene)
		if (is_breakpoint_spliced(*gene, direction, position, exon_annotation_index))
			return true;
	return false;
}

int calculate_segment_score(const alignment_t& alignment, const string& sequence, const exon_annotation_index_t& exon_annotation_index, const assembly_t& assembly) {

	if (assembly.find(alignment.contig) == assembly.end())
		return 0;
	const string& contig_sequence = assembly.at(alignment.contig);

	int score = 0;
	position_t reference_position = alignment.start;
	position_t read_position = 0;
	for (unsigned int i = 0; i < alignment.cigar.size(); ++i) {
		switch (alignment.cigar.operation(i)) {
			case BAM_CSOFT_CLIP:
			case BAM_CHARD_CLIP: // there is no difference between soft- and hard-clipping, because we take the sequence from the SPLIT_READ, which is never hard-clipped
				read_position += alignment.cigar.op_length(i);
				break;
			case BAM_CDEL:
				score--;
				reference_position += alignment.cigar.op_length(i);
				break;
			case BAM_CREF_SKIP:
				if (!is_gap_at_splice_site(reference_position, DOWNSTREAM, alignment.genes, exon_annotation_index) ||
				    !is_gap_at_splice_site(reference_position + alignment.cigar.op_length(i), UPSTREAM, alignment.genes, exon_annotation_index))
					score--; // penalize reference skips except at splice sites
				reference_position += alignment.cigar.op_length(i);
				break;
			case BAM_CINS:
				score--;
				read_position += alignment.cigar.op_length(i);
				break;
			case BAM_CEQUAL:
				score += alignment.cigar.op_length(i);
				// fall through
			case BAM_CDIFF:
				reference_position += alignment.cigar.op_length(i);
				read_position += alignment.cigar.op_length(i);
				break;
			case BAM_CMATCH: // we need to check for mismatches ourselves
				for (unsigned int operation_i = 1; operation_i <= alignment.cigar.op_length(i); ++operation_i) {
					if ((unsigned int) read_position < sequence.size() && (unsigned int) reference_position < contig_sequence.size() && // bases beyond the read sequence or the contig (malformed input) don't score
					    sequence[read_position] == contig_sequence[reference_position])
						score++;
					reference_position++;
					read_position++;
				}
				break;
		}
	}
	return score;
}

int calculate_alignment_score(const mates_t& mates, const exon_annotation_index_t& exon_annotation_index, const assembly_t& assembly) {

	int score = calculate_segment_score(mates[MATE1], mates[MATE1].sequence, exon_annotation_index, assembly) +
	            calculate_segment_score(mates[MATE2], mates[MATE2].sequence, exon_annotation_index, assembly);

	if (mates.size() == 3) { // has a supplementary alignment
		score += calculate_segment_score(mates[SUPPLEMENTARY], (mates[SUPPLEMENTARY].strand == mates[SPLIT_READ].strand) ? mates[SPLIT_READ].sequence : dna_to_reverse_complement(mates[SPLIT_READ].sequence), exon_annotation_index, assembly);
		// penalize if the read is not split at a splice site
		if (!is_gap_at_splice_site((mates[SUPPLEMENTARY].strand == FORWARD) ? mates[SUPPLEMENTARY].end : mates[SUPPLEMENTARY].start, (mates[SUPPLEMENTARY].strand == FORWARD) ? DOWNSTREAM : UPSTREAM, mates[SUPPLEMENTARY].genes, exon_annotation_index) ||
		    !is_gap_at_splice_site((mates[SPLIT_READ].strand == FORWARD) ? mates[SPLIT_READ].start : mates[SPLIT_READ].end, (mates[SPLIT_READ].strand == FORWARD) ? UPSTREAM : DOWNSTREAM, mates[SPLIT_READ].genes, exon_annotation_index))
			score--;
	}

	return score;
}

// deterministically find the fusion with more supporting reads in a pair of fusions
bool fusion_has_more_support(const fusion_t* fusion, const fusion_t* current_best) {
	if (fusion == NULL) {
		return false;
	} else if (current_best == NULL) {
		return true;
	} else if (current_best->supporting_reads() != fusion->supporting_reads()) {
		return current_best->supporting_reads() < fusion->supporting_reads();
	} else if (fusion->gene1->is_protein_coding != current_best->gene1->is_protein_coding) { // preferrably pick protein-coding genes in case of ties
		return fusion->gene1->is_protein_coding;
	} else if (fusion->gene2->is_protein_coding != current_best->gene2->is_protein_coding) {
		return fusion->gene2->is_protein_coding;
	} else if (fusion->contig1 != current_best->contig1) { // all following rules are purely technical tie-breakers for deterministic behavior
		return fusion->contig1 < current_best->contig1;
	} else if (fusion->contig2 != current_best->contig2) {
		return fusion->contig2 < current_best->contig2;
	} else if (fusion->breakpoint1 != current_best->breakpoint1) {
		return fusion->breakpoint1 < current_best->breakpoint1;
	} else if (fusion->breakpoint2 != current_best->breakpoint2) {
		return fusion->breakpoint2 < current_best->breakpoint2;
	} else if (fusion->direction1 != current_best->direction1) {
		return fusion->direction1 < current_best->direction1;
	} else if (fusion->direction2 != current_best->direction2) {
		return fusion->direction2 < current_best->direction2;
	} else if (fusion->gene1->id != current_best->gene1->id) {
		return fusion->gene1->id < current_best->gene1->id;
	} else {
		return fusion->gene2->id < current_best->gene2->id;
	}
}

// this function performs two tasks on multi-mapping reads:
// - when a read is assigned to multiple fusion candidates, is picks the candidate with the most supporting reads 
// - it selects the alignment with the highest alignment score
unsigned int filter_multimappers(chimeric_alignments_t& chimeric_alignments, fusions_t& fusions, const exon_annotation_index_t& exon_annotation_index, const assembly_t& assembly, const unsigned int threads) {

	// for each multi-mapper, find the fusion with the most supporting reads
	// (this is only needed to break ties between multi-mapping alignments, so uniquely mapping reads are skipped)
	unordered_map<mates_t*,fusion_t*> most_supported_fusion;
	for (fusions_t::iterator fusion = fusions.begin(); fusion != fusions.end(); ++fusion) {
		// cycle through split reads 1
		for (auto chimeric_alignment = fusion->second.split_read1_list.begin(); chimeric_alignment != fusion->second.split_read1_list.end(); ++chimeric_alignment) {
			if (!(**chimeric_alignment).second.multimapper)
				continue;
			fusion_t*& current_best = most_supported_fusion[&(**chimeric_alignment).second];
			if (fusion_has_more_support(&fusion->second, current_best))
				current_best = &fusion->second;
		}
		// cycle through split reads 2
		for (auto chimeric_alignment = fusion->second.split_read2_list.begin(); chimeric_alignment != fusion->second.split_read2_list.end(); ++chimeric_alignment) {
			if (!(**chimeric_alignment).second.multimapper)
				continue;
			fusion_t*& current_best = most_supported_fusion[&(**chimeric_alignment).second];
			if (fusion_has_more_support(&fusion->second, current_best))
				current_best = &fusion->second;
		}
		// cycle through discordant mates
		for (auto chimeric_alignment = fusion->second.discordant_mate_list.begin(); chimeric_alignment != fusion->second.discordant_mate_list.end(); ++chimeric_alignment) {
			if (!(**chimeric_alignment).second.multimapper)
				continue;
			fusion_t*& current_best = most_supported_fusion[&(**chimeric_alignment).second];
			if (fusion_has_more_support(&fusion->second, current_best))
				current_best = &fusion->second;
		}
	}

	// calculating the alignment scores is the most expensive part and each score depends only on its own read
	// => calculate the scores of all multi-mapping reads in parallel
	// (mark_multimappers() has marked all alignments which belong to a cluster of multi-mapping alignments)
	vector<chimeric_alignments_t::iterator> multimappers;
	for (chimeric_alignments_t::iterator chimeric_alignment = chimeric_alignments.begin(); chimeric_alignment != chimeric_alignments.end(); ++chimeric_alignment)
		if (chimeric_alignment->second.multimapper)
			multimappers.push_back(chimeric_alignment);
	vector<int> multimapper_scores(multimappers.size());
	parallel_for(multimappers.size(), threads, [&](const size_t i) {
		multimapper_scores[i] = calculate_alignment_score(multimappers[i]->second, exon_annotation_index, assembly);
	});

	// for each group of multi-mapping alignments, pick the one with the highest alignment score
	for (size_t start_of_cluster = 0, end_of_cluster = 0; start_of_cluster < multimappers.size(); start_of_cluster = end_of_cluster) {

		// the alignments are sorted by read name, so related alignments cluster together
		while (end_of_cluster < multimappers.size() && same_read_name_without_hi_tag(multimappers[start_of_cluster]->first, multimappers[end_of_cluster]->first))
			end_of_cluster++;

		// remember the alignment with the best score
		mates_t* best_alignment = NULL;
		int best_alignment_score = INT_MIN;
		for (size_t i = start_of_cluster; i < end_of_cluster; ++i) {
			mates_t* alignment = &multimappers[i]->second;
			if (best_alignment_score < multimapper_scores[i]) {
				best_alignment = alignment;
				best_alignment_score = multimapper_scores[i];
			} else if (best_alignment_score == multimapper_scores[i]) { // when scores tie, pick the alignment that is associated with the fusion with more supporting reads
				if (fusion_has_more_support(most_supported_fusion[alignment], most_supported_fusion[best_alignment]))
					best_alignment = alignment;
			}
		}

		// discard all but the best multi-mapper
		for (size_t i = start_of_cluster; i < end_of_cluster; ++i)
			if (&multimappers[i]->second != best_alignment)
				if (multimappers[i]->second.filter == FILTER_none)
					multimappers[i]->second.filter = FILTER_multimappers;
	}

	// reduce the number of supporting reads if a read was discarded as a multi-mapper
	for (fusions_t::iterator fusion = fusions.begin(); fusion != fusions.end(); ++fusion) {

		if (fusion->second.filter != FILTER_none || fusion->second.supporting_reads() == 0)
			continue;

		// scan split_read1_list
		for (auto chimeric_alignment = fusion->second.split_read1_list.begin(); chimeric_alignment != fusion->second.split_read1_list.end(); ++chimeric_alignment)
			if ((**chimeric_alignment).second.filter == FILTER_multimappers)
				if (fusion->second.split_reads1 > 0)
					fusion->second.split_reads1--;
		// scan split_read2_list
		for (auto chimeric_alignment = fusion->second.split_read2_list.begin(); chimeric_alignment != fusion->second.split_read2_list.end(); ++chimeric_alignment)
			if ((**chimeric_alignment).second.filter == FILTER_multimappers)
				if (fusion->second.split_reads2 > 0)
					fusion->second.split_reads2--;
		// scan discordant_mate_list
		for (auto chimeric_alignment = fusion->second.discordant_mate_list.begin(); chimeric_alignment != fusion->second.discordant_mate_list.end(); ++chimeric_alignment)
			if ((**chimeric_alignment).second.filter == FILTER_multimappers)
				if (fusion->second.discordant_mates > 0)
					fusion->second.discordant_mates--;

		if (fusion->second.supporting_reads() == 0) // it was >0 before discarding multimapping reads
			fusion->second.filter = FILTER_multimappers; // now supporting_reads()==0 => the 'multimappers' filter discarded all supporting reads

	}

	// count remaining fusions
	unsigned int remaining = 0;
	for (fusions_t::iterator fusion = fusions.begin(); fusion != fusions.end(); ++fusion)
		if (fusion->second.filter == FILTER_none)
			remaining++;
	return remaining;
}

