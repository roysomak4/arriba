#ifndef OUTPUT_VIEWER_H
#define OUTPUT_VIEWER_H 1

#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>
#include "common.hpp"
#include "annotation.hpp"
#include "annotate_protein_domains.hpp"
#include "read_stats.hpp"

using namespace std;

// version of the JSON data contract between Arriba and the fusion viewer (viewer/fusion_viewer.html)
const unsigned int VIEWER_SCHEMA_VERSION = 1;

// values of one row of fusions.tsv, as computed by write_fusions_to_file()
// the 5' partner always comes first
struct viewer_row_t {
	const fusion_t* fusion;
	gene_t gene[2];
	string gene_name[2];
	contig_t contig[2];
	position_t breakpoint[2];
	direction_t direction[2];
	string strand[2]; // "<gene strand>/<fusion strand>" as in fusions.tsv
	string site[2];
	unsigned int split_reads[2];
	int coverage[2];
	transcript_t transcript[2]; // transcript used to predict reading frame and peptide sequence (may be NULL)
	string type;
	string confidence;
	string reading_frame;
	string tags;
	string retained_protein_domains;
	string filters;
	string fusion_transcript;
	string peptide_sequence;
};

// collects the data for the fusion viewer while fusions.tsv is written
class viewer_json_t {
	public:
		viewer_json_t(const coverage_t& coverage, const exon_annotation_index_t& exon_annotation_index, const protein_domain_annotation_index_t& protein_domain_annotation_index, const vector<string>& original_contig_names);
		// loads RefSeq IDs of Ensembl transcripts (GENCODE metadata format: Ensembl ID, RefSeq ID, [protein ID]); returns the number of transcripts
		unsigned int load_refseq_ids(const string& refseq_file);
		void add_fusion(const viewer_row_t& row);
		// writes the complete JSON document; cytobands_file may be empty
		void write(const string& output_file, const string& cytobands_file, const string& sample_name, const string& fusions_file, const string& annotation_file, const string& protein_domains_file, const string& alignments_file) const;
	private:
		const coverage_t& coverage;
		const exon_annotation_index_t& exon_annotation_index;
		const protein_domain_annotation_index_t& protein_domain_annotation_index;
		const vector<string>& original_contig_names;
		ostringstream fusions_json;
		unsigned int fusion_count;
		unordered_map< string, vector<string> > refseq_ids; // Ensembl transcript ID => RefSeq transcript IDs
		string refseq_file;
};

// embeds JSON produced by viewer_json_t into the viewer template and writes a standalone HTML report
void write_viewer_html(const string& json_file, const string& html_file);

// derives the name of the JSON file which accompanies an HTML report (report.html => report.json)
string get_viewer_json_file_name(const string& html_file);

// looks for the cytobands file of the Arriba database next to the given database files (e.g., protein_domains_hg38_GRCh38_v2.5.1.gff3 => cytobands_hg38_GRCh38_v2.5.1.tsv)
string find_cytobands_file(const vector<string>& database_files);

#endif /* OUTPUT_VIEWER_H */
