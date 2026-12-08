#include <algorithm>
#include <cctype>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <sys/stat.h>
#include <vector>
#include "common.hpp"
#include "annotation.hpp"
#include "annotate_protein_domains.hpp"
#include "read_compressed_file.hpp"
#include "read_stats.hpp"
#include "options.hpp"
#include "output_viewer.hpp"

using namespace std;

// the viewer template is compiled into the binary (generated from viewer/fusion_viewer.html by the Makefile)
extern const char* const VIEWER_TEMPLATE;
const string VIEWER_DATA_PLACEHOLDER = "__ARRIBA_DATA__";

const position_t VIEWER_FLANK = 1000; // bp shown around a breakpoint, also used as the width of intergenic regions
const unsigned int VIEWER_INTRON_WINDOWS = 20; // number of coverage windows merged into one bin in introns/intergenic regions
const float VIEWER_MERGE_SIMILAR_DOMAINS = 0.9; // drop domains which overlap a bigger domain by at least this fraction (like --mergeDomainsOverlappingBy in draw_fusions.R)

// ---------------------------------------------------------------- JSON emitter

// write a JSON string literal
// in addition to what JSON requires, <, >, & and U+2028/U+2029 are escaped,
// so that the JSON can be embedded in an HTML <script> element without being able to terminate it
void write_json_string(ostream& out, const string& s) {
	out << '"';
	for (string::size_type i = 0; i < s.size(); ++i) {
		const unsigned char c = s[i];
		if (c == '"') {
			out << "\\\"";
		} else if (c == '\\') {
			out << "\\\\";
		} else if (c < 0x20 || c == '<' || c == '>' || c == '&') {
			char escaped[7];
			snprintf(escaped, sizeof(escaped), "\\u%04x", c);
			out << escaped;
		} else if (c == 0xE2 && i + 2 < s.size() && (unsigned char) s[i+1] == 0x80 && ((unsigned char) s[i+2] == 0xA8 || (unsigned char) s[i+2] == 0xA9)) {
			out << (((unsigned char) s[i+2] == 0xA8) ? "\\u2028" : "\\u2029"); // line/paragraph separators are not allowed in JavaScript string literals of older browsers
			i += 2;
		} else {
			out << s[i];
		}
	}
	out << '"';
}

// write "key": with a leading comma, if needed
void write_json_key(ostream& out, const string& key, bool& first) {
	if (!first)
		out << ',';
	first = false;
	write_json_string(out, key);
	out << ':';
}

void write_json_separator(ostream& out, bool& first) {
	if (!first)
		out << ',';
	first = false;
}

// write a string, or null if the string is "." (Arriba's notation for missing values)
void write_json_string_or_null(ostream& out, const string& s) {
	if (s.empty() || s == ".")
		out << "null";
	else
		write_json_string(out, s);
}

// ---------------------------------------------------------------- intervals

typedef pair<position_t,position_t> interval_t; // closed interval [first, second]
typedef vector<interval_t> intervals_t;

// merge intervals which overlap or are within <touching> bp of each other
intervals_t merge_intervals(intervals_t intervals, const position_t touching) {
	sort(intervals.begin(), intervals.end());
	intervals_t merged;
	for (auto interval = intervals.begin(); interval != intervals.end(); ++interval) {
		if (!merged.empty() && interval->first <= merged.back().second + touching)
			merged.back().second = max(merged.back().second, interval->second);
		else
			merged.push_back(*interval);
	}
	return merged;
}

// keep the parts of the intervals that are retained in the fusion
intervals_t clip_at_breakpoint(const intervals_t& intervals, const position_t breakpoint, const direction_t direction) {
	intervals_t clipped;
	for (auto interval = intervals.begin(); interval != intervals.end(); ++interval)
		if (direction == UPSTREAM && interval->second >= breakpoint)
			clipped.push_back(interval_t(max(interval->first, breakpoint), interval->second));
		else if (direction == DOWNSTREAM && interval->first <= breakpoint)
			clipped.push_back(interval_t(interval->first, min(interval->second, breakpoint)));
	return clipped;
}

// project genomic intervals onto the concatenation of the given segments in 5'->3' order
// returns half-open intervals [first, second) in cDNA coordinates, merged where they touch
intervals_t project_to_cdna(const intervals_t& intervals, intervals_t segments, const strand_t strand) {
	sort(segments.begin(), segments.end());
	if (strand == REVERSE)
		reverse(segments.begin(), segments.end());
	intervals_t pieces;
	position_t offset = 0;
	for (auto segment = segments.begin(); segment != segments.end(); ++segment) {
		for (auto interval = intervals.begin(); interval != intervals.end(); ++interval) {
			position_t a = max(interval->first, segment->first);
			position_t b = min(interval->second, segment->second);
			if (a > b)
				continue;
			if (strand == REVERSE)
				pieces.push_back(interval_t(offset + segment->second - b, offset + segment->second - a + 1));
			else
				pieces.push_back(interval_t(offset + a - segment->first, offset + b - segment->first + 1));
		}
		offset += segment->second - segment->first + 1;
	}
	return merge_intervals(pieces, 0);
}

position_t total_length(const intervals_t& intervals) { // of closed intervals
	position_t length = 0;
	for (auto interval = intervals.begin(); interval != intervals.end(); ++interval)
		length += interval->second - interval->first + 1;
	return length;
}

position_t total_half_open_length(const intervals_t& intervals) {
	position_t length = 0;
	for (auto interval = intervals.begin(); interval != intervals.end(); ++interval)
		length += interval->second - interval->first;
	return length;
}

// ---------------------------------------------------------------- annotation lookups

// all exons of the given gene, grouped by transcript, sorted by coordinate
void get_transcripts_of_gene(const gene_t gene, const exon_annotation_index_t& exon_annotation_index, map< string, vector<exon_t> >& transcripts) {
	if (gene->is_dummy || (unsigned int) gene->contig >= exon_annotation_index.size())
		return;
	set<exon_t> exons;
	const exon_contig_annotation_index_t& index = exon_annotation_index[gene->contig];
	for (auto position = index.lower_bound(gene->start); position != index.end() && position->first <= gene->end + 1; ++position)
		for (auto exon = position->second.begin(); exon != position->second.end(); ++exon)
			if ((**exon).gene == gene)
				exons.insert(*exon);
	for (auto exon = exons.begin(); exon != exons.end(); ++exon)
		transcripts[(**exon).transcript->name].push_back(*exon);
	for (auto transcript = transcripts.begin(); transcript != transcripts.end(); ++transcript)
		sort(transcript->second.begin(), transcript->second.end(), [](const exon_t x, const exon_t y) { return x->start < y->start || x->start == y->start && x->end < y->end; });
}

// all protein domains of the given gene
void get_protein_domains_of_gene(const gene_t gene, const protein_domain_annotation_index_t& protein_domain_annotation_index, vector<protein_domain_t>& protein_domains) {
	if (gene->is_dummy || (unsigned int) gene->contig >= protein_domain_annotation_index.size())
		return;
	set<protein_domain_t> unique_domains;
	const protein_domain_contig_annotation_index_t& index = protein_domain_annotation_index[gene->contig];
	for (auto position = index.lower_bound(gene->start); position != index.end() && position->first <= gene->end + 1; ++position)
		for (auto domain = position->second.begin(); domain != position->second.end(); ++domain)
			if ((**domain).gene == gene)
				unique_domains.insert(*domain);
	protein_domains.assign(unique_domains.begin(), unique_domains.end());
	sort(protein_domains.begin(), protein_domains.end(), [](const protein_domain_t x, const protein_domain_t y) { return x->start < y->start || x->start == y->start && (x->end < y->end || x->end == y->end && x->name < y->name); });
}

bool is_splice_site_at_breakpoint(const vector<exon_t>& exons, const position_t breakpoint, const direction_t direction) {
	for (auto exon = exons.begin(); exon != exons.end(); ++exon) {
		position_t boundary = (direction == DOWNSTREAM) ? (**exon).end : (**exon).start;
		if (abs(boundary - breakpoint) <= (int) MAX_SPLICE_SITE_DISTANCE)
			return true;
	}
	return false;
}

vector<string> split_tags(const string& tags) {
	vector<string> result;
	istringstream iss(tags);
	string tag;
	while (getline(iss, tag, ','))
		if (!tag.empty())
			result.push_back(tag);
	return result;
}

// rank of a transcript when the transcript Arriba used is unknown (a simplified version of findExons() in draw_fusions.R)
struct transcript_rank_t {
	int appris;
	bool ccds;
	position_t coding_length;
	position_t exonic_length;
	bool operator<(const transcript_rank_t& other) const {
		if (appris != other.appris) return appris < other.appris;
		if (ccds != other.ccds) return !ccds;
		if (coding_length != other.coding_length) return coding_length < other.coding_length;
		return exonic_length < other.exonic_length;
	}
};

transcript_rank_t rank_transcript(const vector<exon_t>& exons) {
	static const char* const appris_tags[] = { "appris_principal_1", "appris_principal_2", "appris_principal_3", "appris_principal_4", "appris_principal_5", "appris_principal", "appris_candidate_longest", "appris_candidate", "appris_alternative_1", "appris_alternative_2", "appris_alternative" };
	transcript_rank_t rank = { 0, false, 0, 0 };
	vector<string> tags = split_tags(exons[0]->transcript->tags);
	for (auto tag = tags.begin(); tag != tags.end(); ++tag) {
		for (int i = 0; i < 11; ++i)
			if (*tag == appris_tags[i])
				rank.appris = max(rank.appris, 12 - i);
		if (*tag == "CCDS")
			rank.ccds = true;
	}
	for (auto exon = exons.begin(); exon != exons.end(); ++exon) {
		rank.exonic_length += (**exon).end - (**exon).start + 1;
		if ((**exon).coding_region_start != -1 && (**exon).coding_region_end != -1)
			rank.coding_length += (**exon).coding_region_end - (**exon).coding_region_start + 1;
	}
	return rank;
}

// ---------------------------------------------------------------- per-transcript protein analysis

struct viewer_domain_t {
	string id, name, color;
	position_t a, b; // half-open cDNA interval in the retained coding sequence
	unsigned int pct; // retained fraction, computed like the retained_protein_domains column
	position_t aa_from, aa_to; // amino acid range in the full protein
};

void write_protein(ostream& out, const vector<exon_t>& exons, const viewer_row_t& row, const int side, const vector<protein_domain_t>& gene_domains) {

	const strand_t transcript_strand = exons[0]->strand;
	intervals_t cds;
	for (auto exon = exons.begin(); exon != exons.end(); ++exon)
		if ((**exon).coding_region_start != -1 && (**exon).coding_region_end != -1)
			cds.push_back(interval_t((**exon).coding_region_start, (**exon).coding_region_end));
	if (cds.empty()) {
		out << "{\"status\":\"noncoding\"}";
		return;
	}

	const intervals_t retained_cds = clip_at_breakpoint(cds, row.breakpoint[side], row.direction[side]);
	const position_t retained_length = total_length(retained_cds);
	const position_t full_length = total_length(cds);

	string status = "ok";
	const string strand_gene = row.strand[side].substr(0, row.strand[side].find('/'));
	const string strand_fusion = (row.strand[side].find('/') != string::npos) ? row.strand[side].substr(row.strand[side].find('/') + 1) : ".";
	if (retained_length == 0)
		status = "none-retained";
	else if (strand_fusion == ".")
		status = "no-strand";
	else if (strand_gene != strand_fusion)
		status = "antisense";

	out << "{\"status\":\"" << status << "\",\"length\":" << retained_length << ",\"fullLength\":" << full_length;
	if (retained_length == 0) {
		out << ",\"boundaries\":[],\"domains\":[]}";
		return;
	}

	// exon boundaries inside the retained coding sequence, in cDNA units
	intervals_t ordered_cds = retained_cds;
	sort(ordered_cds.begin(), ordered_cds.end());
	if (transcript_strand == REVERSE)
		reverse(ordered_cds.begin(), ordered_cds.end());
	out << ",\"boundaries\":[";
	position_t offset = 0;
	for (auto segment = ordered_cds.begin(); segment + 1 < ordered_cds.end(); ++segment) {
		offset += segment->second - segment->first + 1;
		out << ((segment != ordered_cds.begin()) ? "," : "") << offset;
	}
	out << "]";

	// group the domains of the gene by name, like the retained_protein_domains column
	map< string, vector<protein_domain_t> > domains_by_name;
	for (auto domain = gene_domains.begin(); domain != gene_domains.end(); ++domain)
		domains_by_name[(**domain).name].push_back(*domain);

	vector<viewer_domain_t> domains;
	for (auto group = domains_by_name.begin(); group != domains_by_name.end(); ++group) {

		// retained fraction as in annotate_retained_protein_domains() => identical to the retained_protein_domains column
		unsigned int length = 0, retained_bases = 0;
		intervals_t genomic;
		for (auto domain = group->second.begin(); domain != group->second.end(); ++domain) {
			length += (**domain).end - (**domain).start + 1;
			if (row.direction[side] == UPSTREAM && (**domain).end >= row.breakpoint[side])
				retained_bases += (**domain).end - max((**domain).start, row.breakpoint[side]) + 1;
			else if (row.direction[side] == DOWNSTREAM && (**domain).start <= row.breakpoint[side])
				retained_bases += min((**domain).end, row.breakpoint[side]) - (**domain).start + 1;
			if ((**domain).strand == transcript_strand)
				genomic.push_back(interval_t((**domain).start, (**domain).end));
		}
		if (genomic.empty())
			continue;

		// position of the domain in this transcript
		intervals_t in_full = project_to_cdna(genomic, cds, transcript_strand);
		if (total_half_open_length(in_full) == 0)
			continue; // domain does not overlap the coding sequence of this transcript
		intervals_t in_retained = project_to_cdna(genomic, retained_cds, transcript_strand);
		if (total_half_open_length(in_retained) == 0)
			continue;

		for (auto piece = in_retained.begin(); piece != in_retained.end(); ++piece) {
			viewer_domain_t viewer_domain;
			viewer_domain.id = group->second[0]->id;
			viewer_domain.name = group->first;
			viewer_domain.color = group->second[0]->color;
			viewer_domain.a = piece->first;
			viewer_domain.b = piece->second;
			viewer_domain.pct = (length > 0) ? retained_bases * 100 / length : 0;
			viewer_domain.aa_from = in_full.front().first / 3 + 1;
			viewer_domain.aa_to = (in_full.back().second + 2) / 3;
			domains.push_back(viewer_domain);
		}
	}

	// drop near-duplicates of bigger domains (like mergeDomainsOverlappingBy in draw_fusions.R)
	stable_sort(domains.begin(), domains.end(), [](const viewer_domain_t& x, const viewer_domain_t& y) { return x.b - x.a > y.b - y.a; });
	vector<viewer_domain_t> kept;
	for (auto domain = domains.begin(); domain != domains.end(); ++domain) {
		bool similar = false;
		for (auto k = kept.begin(); k != kept.end() && !similar; ++k)
			similar = (float) (abs(k->a - domain->a) + abs(k->b - domain->b)) / (domain->b - domain->a) <= 1 - VIEWER_MERGE_SIMILAR_DOMAINS;
		if (!similar)
			kept.push_back(*domain);
	}
	stable_sort(kept.begin(), kept.end(), [](const viewer_domain_t& x, const viewer_domain_t& y) { return x.a < y.a; });

	out << ",\"domains\":[";
	for (auto domain = kept.begin(); domain != kept.end(); ++domain) {
		bool first = true;
		out << ((domain != kept.begin()) ? "," : "") << "{";
		write_json_key(out, "id", first); write_json_string(out, domain->id);
		write_json_key(out, "name", first); write_json_string(out, domain->name);
		write_json_key(out, "color", first); write_json_string(out, domain->color.empty() ? "#cccccc" : domain->color);
		write_json_key(out, "a", first); out << domain->a;
		write_json_key(out, "b", first); out << domain->b;
		write_json_key(out, "pct", first); out << domain->pct;
		write_json_key(out, "aa", first); out << "[" << domain->aa_from << "," << domain->aa_to << "]";
		out << "}";
	}
	out << "]}";
}

// ---------------------------------------------------------------- coverage

// coverage around one partner from Arriba's coverage windows: one bin per window in exons, coarse bins in introns
void write_coverage_track(ostream& out, const coverage_t& coverage, const contig_t contig, const position_t region_start, const position_t region_end, const intervals_t& exon_union) {

	if ((unsigned int) contig >= coverage.coverage.size() || coverage.coverage[contig].empty()) {
		out << "null"; // no coverage information for this contig (e.g., not an interesting contig)
		return;
	}
	const vector<unsigned short int>& windows = coverage.coverage[contig];

	out << "{\"source\":\"arriba\",\"resolution\":" << COVERAGE_RESOLUTION << ",\"segments\":[";
	bool first = true;
	auto exon = exon_union.begin();
	unsigned int intron_windows = 0;
	unsigned long int intron_sum = 0;
	position_t intron_start = 0;
	const unsigned int first_window = max(region_start, 0) / COVERAGE_RESOLUTION;
	const unsigned int last_window = min((unsigned int) (region_end / COVERAGE_RESOLUTION), (unsigned int) windows.size() - 1);
	for (unsigned int window = first_window; window <= last_window; ++window) {
		const position_t window_start = window * COVERAGE_RESOLUTION;
		const position_t window_end = window_start + COVERAGE_RESOLUTION - 1;
		while (exon != exon_union.end() && exon->second < window_start)
			++exon;
		const bool exonic = exon != exon_union.end() && exon->first <= window_end;

		// flush pending intron bin
		if (intron_windows > 0 && (exonic || intron_windows == VIEWER_INTRON_WINDOWS)) {
			write_json_separator(out, first);
			out << "[" << (intron_start+1) << "," << (window_start) << "," << ((intron_sum + intron_windows/2) / intron_windows) << ",\"i\"]";
			intron_windows = 0;
			intron_sum = 0;
		}

		if (exonic) {
			write_json_separator(out, first);
			out << "[" << (window_start+1) << "," << (window_end+1) << "," << windows[window] << ",\"e\"]";
		} else {
			if (intron_windows == 0)
				intron_start = window_start;
			intron_windows++;
			intron_sum += windows[window];
		}
	}
	if (intron_windows > 0) {
		write_json_separator(out, first);
		out << "[" << (intron_start+1) << "," << (intron_start + intron_windows * COVERAGE_RESOLUTION) << "," << ((intron_sum + intron_windows/2) / intron_windows) << ",\"i\"]";
	}
	out << "]}";
}

// ---------------------------------------------------------------- per-fusion data

viewer_json_t::viewer_json_t(const coverage_t& c, const exon_annotation_index_t& e, const protein_domain_annotation_index_t& p, const vector<string>& o):
	coverage(c), exon_annotation_index(e), protein_domain_annotation_index(p), original_contig_names(o), fusion_count(0) {}

// a RefSeq accession, such as NM_001234.5 or NR_012345.1
bool is_refseq_id(const string& id) {
	if (id.size() < 4 || !isupper(id[0]) || !isupper(id[1]) || id[2] != '_')
		return false;
	bool dot = false;
	for (size_t i = 3; i < id.size(); ++i) {
		if (id[i] == '.' && !dot && i > 3 && i + 1 < id.size())
			dot = true;
		else if (!isdigit(id[i]))
			return false;
	}
	return true;
}

unsigned int viewer_json_t::load_refseq_ids(const string& file_path) {
	refseq_file = file_path;
	autodecompress_file_t file(file_path);
	string line;
	unsigned int malformed = 0;
	while (file.getline(line)) {
		if (line.empty() || line[0] == '#')
			continue;
		tsv_stream_t tsv(line);
		string ensembl_id, refseq_id;
		tsv >> ensembl_id >> refseq_id;
		if (tsv.fail() || ensembl_id.empty() || !is_refseq_id(refseq_id)) {
			malformed++;
			continue;
		}
		vector<string>& ids = refseq_ids[ensembl_id];
		if (find(ids.begin(), ids.end(), refseq_id) == ids.end())
			ids.push_back(refseq_id);
	}
	if (malformed > 0)
		cerr << "WARNING: ignored " << malformed << " malformed lines in RefSeq file: " << file_path << endl;
	return refseq_ids.size();
}

void viewer_json_t::add_fusion(const viewer_row_t& row) {

	ostream& out = fusions_json;
	if (fusion_count > 0)
		out << ",";

	bool first = true;
	out << "{";
	write_json_key(out, "index", first); out << fusion_count;
	write_json_key(out, "name", first); write_json_string(out, row.gene_name[0] + "::" + row.gene_name[1]);
	write_json_key(out, "type", first); write_json_string(out, row.type);
	write_json_key(out, "confidence", first); write_json_string(out, row.confidence);
	write_json_key(out, "readingFrame", first); write_json_string(out, row.reading_frame);
	write_json_key(out, "tags", first); write_json_string(out, row.tags);
	write_json_key(out, "filters", first); write_json_string(out, row.filters);
	write_json_key(out, "discordantMates", first); out << row.fusion->discordant_mates;
	write_json_key(out, "retainedDomainsColumn", first); write_json_string(out, row.retained_protein_domains);
	write_json_key(out, "fusionTranscript", first); write_json_string(out, row.fusion_transcript);
	write_json_key(out, "peptide", first); write_json_string(out, row.peptide_sequence);
	write_json_key(out, "readIds", first); out << "null"; // can be very long => left out for now

	write_json_key(out, "sides", first);
	out << "[";
	for (int side = 0; side <= 1; ++side) {
		const gene_t gene = row.gene[side];
		const contig_t contig = row.contig[side];
		const position_t breakpoint = row.breakpoint[side];
		const string original_contig = (contig < original_contig_names.size()) ? original_contig_names[contig] : "";
		bool first_side = true;
		out << ((side == 1) ? "," : "") << "{";
		write_json_key(out, "gene", first_side); write_json_string(out, row.gene_name[side]);
		write_json_key(out, "geneId", first_side); write_json_string(out, gene->is_dummy ? "." : gene->gene_id);
		write_json_key(out, "contig", first_side); write_json_string(out, removeChr(original_contig));
		write_json_key(out, "displayContig", first_side); write_json_string(out, original_contig);
		write_json_key(out, "bp", first_side); out << (breakpoint + 1);
		write_json_key(out, "direction", first_side); write_json_string(out, (row.direction[side] == UPSTREAM) ? "upstream" : "downstream");
		write_json_key(out, "site", first_side); write_json_string(out, row.site[side]);
		const string::size_type slash = row.strand[side].find('/');
		write_json_key(out, "strandGene", first_side); write_json_string(out, row.strand[side].substr(0, slash));
		write_json_key(out, "strandFusion", first_side); write_json_string(out, (slash != string::npos) ? row.strand[side].substr(slash + 1) : ".");
		write_json_key(out, "splitReads", first_side); out << row.split_reads[side];
		write_json_key(out, "coverage", first_side);
		if (row.coverage[side] >= 0)
			out << row.coverage[side];
		else
			out << "null";

		// transcripts of the gene
		map< string, vector<exon_t> > transcripts;
		get_transcripts_of_gene(gene, exon_annotation_index, transcripts);
		vector<protein_domain_t> gene_domains;
		get_protein_domains_of_gene(gene, protein_domain_annotation_index, gene_domains);

		// pick the transcript to show by default
		string selected;
		if (row.transcript[side] != NULL && transcripts.find(row.transcript[side]->name) != transcripts.end()) {
			selected = row.transcript[side]->name; // the transcript Arriba used to predict the reading frame
		} else {
			bool selected_spliced = false;
			transcript_rank_t best_rank = { -1, false, -1, -1 };
			for (auto transcript = transcripts.begin(); transcript != transcripts.end(); ++transcript) {
				bool spliced = is_splice_site_at_breakpoint(transcript->second, breakpoint, row.direction[side]);
				transcript_rank_t rank = rank_transcript(transcript->second);
				if (selected.empty() || spliced && !selected_spliced || spliced == selected_spliced && best_rank < rank) {
					selected = transcript->first;
					selected_spliced = spliced;
					best_rank = rank;
				}
			}
		}

		// order: provided transcript first, then those with a splice site at the breakpoint, then by name
		vector< pair< tuple<bool,bool,string>, const vector<exon_t>* > > ordered;
		for (auto transcript = transcripts.begin(); transcript != transcripts.end(); ++transcript) {
			const transcript_t t = transcript->second[0]->transcript;
			bool provided = row.transcript[side] != NULL && t->name == row.transcript[side]->name;
			bool spliced = is_splice_site_at_breakpoint(transcript->second, breakpoint, row.direction[side]);
			ordered.push_back(make_pair(make_tuple(!provided, !spliced, t->display_name.empty() ? t->name : t->display_name), &transcript->second));
		}
		sort(ordered.begin(), ordered.end(), [](const pair< tuple<bool,bool,string>, const vector<exon_t>* >& x, const pair< tuple<bool,bool,string>, const vector<exon_t>* >& y) { return x.first < y.first; });

		intervals_t all_exons;
		write_json_key(out, "transcripts", first_side);
		out << "[";
		if (transcripts.empty()) {
			// intergenic or unannotated breakpoint: show a window around the breakpoint like draw_fusions.R
			const string id = removeChr(original_contig) + ":" + to_string(static_cast<long long int>(breakpoint + 1));
			selected = id;
			bool first_transcript = true;
			out << "{";
			write_json_key(out, "id", first_transcript); write_json_string(out, id);
			write_json_key(out, "name", first_transcript); write_json_string(out, "intergenic");
			write_json_key(out, "type", first_transcript); write_json_string(out, "intergenic");
			write_json_key(out, "strand", first_transcript); write_json_string(out, ".");
			write_json_key(out, "tags", first_transcript); out << "[]";
			write_json_key(out, "provided", first_transcript); out << "false";
			write_json_key(out, "spliceMatch", first_transcript); out << "false";
			write_json_key(out, "intergenic", first_transcript); out << "true";
			write_json_key(out, "exons", first_transcript); out << "[[" << max(1, breakpoint + 1 - VIEWER_FLANK) << "," << (breakpoint + 1 + VIEWER_FLANK) << ",null]]";
			write_json_key(out, "cds", first_transcript); out << "[]";
			write_json_key(out, "protein", first_transcript); out << "{\"status\":\"noncoding\"}";
			out << "}";
		}
		for (auto o = ordered.begin(); o != ordered.end(); ++o) {
			const vector<exon_t>& exons = *(o->second);
			const transcript_t t = exons[0]->transcript;
			const strand_t strand = exons[0]->strand;
			bool first_transcript = true;
			out << ((o != ordered.begin()) ? "," : "") << "{";
			write_json_key(out, "id", first_transcript); write_json_string(out, t->name);
			write_json_key(out, "name", first_transcript); write_json_string(out, t->display_name.empty() ? t->name : t->display_name);
			write_json_key(out, "type", first_transcript); write_json_string(out, t->biotype);
			write_json_key(out, "strand", first_transcript); write_json_string(out, (strand == FORWARD) ? "+" : "-");
			write_json_key(out, "tags", first_transcript);
			out << "[";
			vector<string> tags = split_tags(t->tags);
			sort(tags.begin(), tags.end());
			tags.erase(unique(tags.begin(), tags.end()), tags.end());
			for (auto tag = tags.begin(); tag != tags.end(); ++tag) {
				out << ((tag != tags.begin()) ? "," : "");
				write_json_string(out, *tag);
			}
			out << "]";
			write_json_key(out, "provided", first_transcript); out << (!get<0>(o->first) ? "true" : "false");
			write_json_key(out, "spliceMatch", first_transcript); out << (!get<1>(o->first) ? "true" : "false");
			auto refseq = refseq_ids.find(t->name);
			if (refseq != refseq_ids.end()) {
				write_json_key(out, "refseq", first_transcript);
				out << "[";
				for (auto id = refseq->second.begin(); id != refseq->second.end(); ++id) {
					out << ((id != refseq->second.begin()) ? "," : "");
					write_json_string(out, *id);
				}
				out << "]";
			}
			write_json_key(out, "exons", first_transcript);
			out << "[";
			for (size_t i = 0; i < exons.size(); ++i) {
				const unsigned int exon_number = (strand == FORWARD) ? i + 1 : exons.size() - i;
				out << ((i > 0) ? "," : "") << "[" << (exons[i]->start+1) << "," << (exons[i]->end+1) << "," << exon_number << "]";
				all_exons.push_back(interval_t(exons[i]->start, exons[i]->end));
			}
			out << "]";
			write_json_key(out, "cds", first_transcript);
			out << "[";
			bool first_cds = true;
			for (auto exon = exons.begin(); exon != exons.end(); ++exon)
				if ((**exon).coding_region_start != -1 && (**exon).coding_region_end != -1) {
					write_json_separator(out, first_cds);
					out << "[" << ((**exon).coding_region_start+1) << "," << ((**exon).coding_region_end+1) << "]";
				}
			out << "]";
			write_json_key(out, "protein", first_transcript);
			write_protein(out, exons, row, side, gene_domains);
			out << "}";
		}
		out << "]";
		write_json_key(out, "selected", first_side); write_json_string(out, selected);

		// coverage around the gene and the breakpoint
		intervals_t exon_union = merge_intervals(all_exons, 1);
		position_t region_start = breakpoint - VIEWER_FLANK;
		position_t region_end = breakpoint + VIEWER_FLANK;
		if (!exon_union.empty()) {
			region_start = min(region_start, exon_union.front().first);
			region_end = max(region_end, exon_union.back().second);
		}
		write_json_key(out, "coverageTrack", first_side);
		write_coverage_track(out, coverage, contig, region_start, region_end, exon_union);
		out << "}";
	}
	out << "]}";
	fusion_count++;
}

// ---------------------------------------------------------------- whole document

string base_name(const string& path) {
	string::size_type slash = path.find_last_of('/');
	return (slash == string::npos) ? path : path.substr(slash + 1);
}

bool file_exists(const string& path) {
	struct stat buffer;
	return stat(path.c_str(), &buffer) == 0 && S_ISREG(buffer.st_mode);
}

// sort contigs naturally: numbers first (numerically), then names (alphabetically)
bool sort_contigs_naturally(const string& x, const string& y) {
	bool x_numeric = !x.empty() && x.find_first_not_of("0123456789") == string::npos;
	bool y_numeric = !y.empty() && y.find_first_not_of("0123456789") == string::npos;
	if (x_numeric != y_numeric)
		return x_numeric;
	if (x_numeric)
		return atol(x.c_str()) < atol(y.c_str());
	return x < y;
}

void write_genome(ostream& out, const string& cytobands_file) {

	if (cytobands_file.empty()) {
		out << "null";
		return;
	}

	map< string, vector< tuple<position_t,position_t,string,string> > > bands;
	autodecompress_file_t file(cytobands_file);
	string line;
	bool header = true;
	while (file.getline(line)) {
		if (header) { // skip header line
			header = false;
			continue;
		}
		if (line.empty() || line[0] == '#')
			continue;
		tsv_stream_t tsv(line);
		string contig, name, giemsa;
		position_t start, end;
		tsv >> contig >> start >> end >> name >> giemsa;
		if (tsv.fail() || contig.empty()) {
			cerr << "WARNING: failed to parse line in cytobands file: " << line << endl;
			continue;
		}
		bands[removeChr(contig)].push_back(make_tuple(start, end, name, giemsa));
	}

	vector<string> contigs;
	for (auto contig = bands.begin(); contig != bands.end(); ++contig) {
		contigs.push_back(contig->first);
		sort(contig->second.begin(), contig->second.end());
	}
	sort(contigs.begin(), contigs.end(), sort_contigs_naturally);

	out << "{\"contigs\":[";
	for (auto contig = contigs.begin(); contig != contigs.end(); ++contig) {
		position_t length = 0;
		for (auto band = bands[*contig].begin(); band != bands[*contig].end(); ++band)
			length = max(length, get<1>(*band));
		out << ((contig != contigs.begin()) ? "," : "") << "{\"name\":";
		write_json_string(out, *contig);
		out << ",\"length\":" << length << "}";
	}
	out << "],\"bands\":{";
	bool first = true;
	for (auto contig = contigs.begin(); contig != contigs.end(); ++contig) {
		write_json_key(out, *contig, first);
		out << "[";
		for (auto band = bands[*contig].begin(); band != bands[*contig].end(); ++band) {
			out << ((band != bands[*contig].begin()) ? "," : "") << "[" << get<0>(*band) << "," << get<1>(*band) << ",";
			write_json_string(out, get<2>(*band));
			out << ",";
			write_json_string(out, get<3>(*band));
			out << "]";
		}
		out << "]";
	}
	out << "}}";
}

void viewer_json_t::write(const string& output_file, const string& cytobands_file, const string& sample_name, const string& fusions_file, const string& annotation_file, const string& protein_domains_file, const string& alignments_file) const {

	ofstream out(output_file);
	crash(!out.is_open(), "failed to open output file: " + output_file);

	char generated[32];
	time_t now = time(0);
	strftime(generated, sizeof(generated), "%Y-%m-%dT%H:%M:%S", localtime(&now));

	// file names only (no directories), so that the report does not reveal local paths when shared
	bool first = true;
	out << "{";
	write_json_key(out, "schemaVersion", first); out << VIEWER_SCHEMA_VERSION;
	write_json_key(out, "meta", first);
	{
		bool first_meta = true;
		out << "{";
		write_json_key(out, "sampleName", first_meta); write_json_string(out, sample_name);
		write_json_key(out, "fusionsFile", first_meta); write_json_string(out, base_name(fusions_file));
		write_json_key(out, "annotation", first_meta); write_json_string_or_null(out, base_name(annotation_file));
		write_json_key(out, "proteinDomains", first_meta); write_json_string_or_null(out, base_name(protein_domains_file));
		write_json_key(out, "cytobands", first_meta); write_json_string_or_null(out, base_name(cytobands_file));
		write_json_key(out, "refseq", first_meta); write_json_string_or_null(out, base_name(refseq_file));
		write_json_key(out, "alignments", first_meta); write_json_string_or_null(out, base_name(alignments_file));
		write_json_key(out, "arribaVersion", first_meta); write_json_string(out, ARRIBA_VERSION);
		write_json_key(out, "generated", first_meta); write_json_string(out, generated);
		out << "}";
	}
	write_json_key(out, "genome", first); write_genome(out, cytobands_file);
	write_json_key(out, "fusions", first); out << "[" << fusions_json.str() << "]";
	out << "}" << endl;

	out.close();
	crash(out.bad(), "failed to write to file: " + output_file);
}

// ---------------------------------------------------------------- HTML report

string get_viewer_json_file_name(const string& html_file) {
	string::size_type dot = html_file.find_last_of('.');
	string::size_type slash = html_file.find_last_of('/');
	if (dot != string::npos && (slash == string::npos || dot > slash)) {
		string extension = html_file.substr(dot);
		transform(extension.begin(), extension.end(), extension.begin(), ::tolower);
		if (extension == ".html" || extension == ".htm")
			return html_file.substr(0, dot) + ".json";
	}
	return html_file + ".json";
}

string read_whole_file(const string& path) {
	ifstream in(path, ios::binary);
	crash(!in.is_open(), "failed to open file: " + path);
	ostringstream content;
	content << in.rdbuf();
	crash(in.bad(), "failed to read file: " + path);
	return content.str();
}

void write_viewer_html(const string& json_file, const string& html_file) {

	// load the template (an external file can be given for viewer development)
	string html_template;
	const char* template_override = getenv("ARRIBA_VIEWER_TEMPLATE");
	if (template_override != NULL && *template_override != '\0') {
		cerr << "WARNING: using viewer template from '" << template_override << "' (ARRIBA_VIEWER_TEMPLATE)" << endl;
		html_template = read_whole_file(template_override);
	} else {
		html_template = VIEWER_TEMPLATE;
	}
	string::size_type placeholder = html_template.find(VIEWER_DATA_PLACEHOLDER);
	crash(placeholder == string::npos || html_template.find(VIEWER_DATA_PLACEHOLDER, placeholder + 1) != string::npos, "viewer template must contain the placeholder " + VIEWER_DATA_PLACEHOLDER + " exactly once");

	// load the data
	string json = read_whole_file(json_file);
	string::size_type start = json.find_first_not_of(" \t\r\n");
	crash(start == string::npos || json[start] != '{' || json.find("\"schemaVersion\":") == string::npos, "file does not look like fusion viewer data (JSON written by Arriba with -w): " + json_file);

	// the data goes into a <script type="application/json"> element, which the viewer parses with JSON.parse()
	// in valid JSON, '<' can only occur inside strings => escaping it everywhere keeps the data valid and
	// makes it impossible to terminate the <script> element, even if the JSON file was tampered with
	string escaped;
	escaped.reserve(json.size());
	for (string::size_type i = 0; i < json.size(); ++i)
		if (json[i] == '<')
			escaped += "\\u003c";
		else
			escaped += json[i];

	ofstream out(html_file);
	crash(!out.is_open(), "failed to open output file: " + html_file);
	out << html_template.substr(0, placeholder) << escaped << html_template.substr(placeholder + VIEWER_DATA_PLACEHOLDER.size());
	out.close();
	crash(out.bad(), "failed to write to file: " + html_file);
}

// ---------------------------------------------------------------- database files

string find_cytobands_file(const vector<string>& database_files) {
	static const char* const prefixes[] = { "protein_domains_", "blacklist_", "known_fusions_" };
	for (auto database_file = database_files.begin(); database_file != database_files.end(); ++database_file) {
		if (database_file->empty())
			continue;
		const string::size_type slash = database_file->find_last_of('/');
		const string directory = (slash == string::npos) ? "" : database_file->substr(0, slash + 1);
		string name = base_name(*database_file);
		for (int i = 0; i < 3; ++i) {
			const string prefix = prefixes[i];
			if (name.compare(0, prefix.size(), prefix) != 0)
				continue;
			string suffix = name.substr(prefix.size()); // e.g., hg38_GRCh38_v2.5.1.gff3
			const string extensions[] = { ".gz", ".gff3", ".tsv" };
			for (int e = 0; e < 3; ++e)
				if (suffix.size() > extensions[e].size() && suffix.compare(suffix.size() - extensions[e].size(), extensions[e].size(), extensions[e]) == 0)
					suffix = suffix.substr(0, suffix.size() - extensions[e].size());
			const string candidates[] = { directory + "cytobands_" + suffix + ".tsv", directory + "cytobands_" + suffix + ".tsv.gz" };
			for (int c = 0; c < 2; ++c)
				if (file_exists(candidates[c]))
					return candidates[c];
		}
	}
	return "";
}
