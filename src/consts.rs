pub const KORE_VERSION: &str = env!("CARGO_PKG_VERSION");
pub const DEFAULT_THREADS: usize = 30;
pub const DEFAULT_SEED: u64 = 42;

//EXTERNAL TOOLS (expected on PATH via the conda env)
pub const PARSNP_BIN: &str = "parsnp";
pub const SKANI_BIN: &str = "skani";
pub const BLASTN_BIN: &str = "blastn";
pub const MAKEBLASTDB_BIN: &str = "makeblastdb";

//BUILD: genome sampling
pub const DEFAULT_CLUSTER_ANI: f64 = 99.5; //ANI (%) genomes are clustered at before sampling
pub const REPORT_CLUSTER_ANI: [f64; 4] = [99.9, 99.5, 99.0, 98.0]; //cluster counts recorded at these ANIs (information only)
pub const SKANI_MISSING_ANI: f64 = 80.0; //ANI for pairs skani does not report
pub const SKANI_KEEP_COLUMNS: usize = 5;
pub const DEFAULT_N_GENOMES: usize = 100; //genomes per parsnp replicate
pub const DEFAULT_REPLICATES: usize = 1;
pub const MAX_PARALLEL_PARSNP: usize = 4;
pub const DEFAULT_MIN_GENOMES: usize = 5; //species with fewer genomes in a --species-table are skipped
pub const DEFAULT_CORES_AT_ONCE: usize = 1;

//small core build for unusualy small core genomes
pub const SMALL_CORE_FRACTION: f64 = 0.40;
pub const SMALL_CORE_MIN_GENOMES: usize = 25; //fewer build genomes: replicates of 10 gain little over one alignment
pub const SMALL_CORE_N_GENOMES: usize = 10;
pub const SMALL_CORE_MAX_REPLICATES: usize = 25;
pub const SMALL_CORE_DIR: &str = "small_core"; //intermediate subfolder of the rebuild

//BUILD: LCB filters
pub const DEFAULT_MIN_LCB_LENGTH: usize = 150;
pub const DEFAULT_MAX_LCB_DIVERSITY: f64 = 0.15; //max fraction of variable columns (raised to DIVERSITY_PERCENTILE if higher)
pub const DIVERSITY_PERCENTILE: f64 = 95.0;
pub const DEFAULT_REPLICATE_IDENTITY: f64 = 95.0; //min blast identity (%) for an LCB hit in another replicate
pub const BLAST_EVALUE: &str = "1e-10";
pub const BLAST_MAX_TARGETS: &str = "50";

//FILES
pub const DEFAULT_BUILD_OUTPUT: &str = "kore_build";
pub const DEFAULT_OUT_FOLDER: &str = "kore_output";
pub const CORE_FASTA: &str = "core.fasta";
pub const CORE_TSV: &str = "core_lcbs.tsv";
pub const LOG_FILE: &str = "kore.log";
pub const INTERMEDIATE_DIR: &str = "intermediate"; //deleted unless --keep-intermediate
pub const SAMPLED_GENOMES: &str = "sampled_genomes.tsv";
pub const SKANI_ANI: &str = "skani_ani.tsv.gz"; //reused by later builds
pub const SKANI_GENOMES: &str = "skani_genomes.txt";
pub const REPORT_TSV: &str = "report.tsv";
pub const ALIGNMENTS_TSV: &str = "alignments.tsv";
pub const CONTAMINANTS_TSV: &str = "contaminants.tsv";

//KORE DB: <db>/cores/<species>/, species.tsv, masks/, cores.sketch
pub const DEFAULT_DB: &str = "kore_db";
pub const DB_ENV: &str = "KORE_DB"; //environment variable with the default db
pub const DB_CORES_DIR: &str = "cores";
pub const DB_SPECIES: &str = "species.tsv";
pub const DB_MASKS_DIR: &str = "masks";
pub const DB_SEP: char = '|'; //<species>|<lcb> in combined sequence names
pub const SPECIES_GENOMES: &str = "genomes.txt";
pub const SPECIES_INFO: &str = "info.tsv";
pub const BUILD_OUTPUT: &str = "build_output.log"; //kept only when a species build fails
pub const CALIBRATION_LCBS: &str = "calibration.tsv";
pub const CALIBRATION_GENOMES: &str = "calibration_genomes.tsv";
pub const CALIBRATION_N: usize = 20; //build genomes mapped back for calibration
pub const AGGREGATE_FASTA: &str = "aggregate.fasta"; //every core, for building the masks
pub const AGGREGATE_INDEX: &str = "aggregate.mmi";
pub const MASK_RELATIVES_SUFFIX: &str = ".relatives.tsv";

//MASKS: relatives' core sequence a species' own genomes carry, ignored when calling that relative as a contaminant
pub const DEFAULT_MASK_GENOMES: usize = 100;
pub const MASK_IDENTITY: f64 = 95.0; //= FOREIGN_IDENTITY
pub const MASK_TILE: usize = 5_000; //build genomes cut into contig-sized tiles...
pub const MASK_TILE_STEP: usize = 2_500; //...every this many bp
pub const AGGREGATE_SECONDARY_RATIO: f32 = 0.2; //minimap2 -p for the tiles
pub const AGGREGATE_MAX_SECONDARY: i32 = 100; //minimap2 -N for the tiles

//GTDB TAXONOMY (downloaded on first use)
pub const GTDB_RELEASE: &str = "r232";
pub const GTDB_URL: &str = "https://data.gtdb.ecogenomic.org/releases/release232/232.0";
pub const GTDB_FILES: [&str; 2] = ["bac120_taxonomy_r232.tsv.gz", "ar53_taxonomy_r232.tsv.gz"];
pub const TAXONOMY_ENV: &str = "KORE_TAXONOMY"; //default ~/.kore/gtdb_<release>
pub const UNLISTED_GROUP: &str = "unlisted"; //species not in GTDB (--allow-unlisted): no relatives

//ALIGNMENT (minimap2 asm20, core -> assembly)
pub const MM_SECONDARY_RATIO: f32 = 0.2; //-p: keeps partial second copies
pub const MM_MAX_SECONDARY: i32 = 20; //-N
pub const MM_MIN_CHAIN_SCORE: i32 = 30; //-m: keeps short LCBs
pub const MM_MIN_DP_SCORE: i32 = 40; //-s: keeps short LCBs
pub const MIN_ALN_IDENTITY: f64 = 80.0; //min identity (%) of an alignment to count
pub const MIN_ALN_LEN: i32 = 100; //min alignment block length to count

//SKETCHING (sketch.rs)
pub const SKETCH_FILE: &str = "cores.sketch";
pub const SKETCH_K: usize = 31;
pub const SKETCH_SCALE: u64 = 200; //keeps ~1 in this many k-mers
pub const SKETCH_CANDIDATES: usize = 25; //candidate species per assembly, at most (species + contaminant candidates)
pub const SKETCH_SPECIES_CANDIDATES: usize = 3; //best by containment: mapped onto the whole assembly, the species is one of them
pub const SKETCH_CONTAMINANT_CONTAINMENT: f64 = 0.001; //min reassigned containment of a contaminant candidate
pub const SKETCH_MIN_SHARED: u32 = 2; //min shared k-mers for a candidate

//SPECIES MATCH: is the assembly the species? (otherwise estimates are NA)
//An LCB's bar = min(SPECIES_MATCH_IDENTITY, its lowest identity in the species' own genomes - SPECIES_MATCH_MARGIN)
pub const SPECIES_MATCH_IDENTITY: f64 = 97.0;
pub const SPECIES_MATCH_MARGIN: f64 = 0.5;
pub const SPECIES_MATCH_FRACTION: f64 = 60.0; //min % of found LCBs passing their bar
pub const SPECIES_MATCH_MIN_COVERAGE: f64 = 50.0; //an LCB is found when its best alignment covers this % of it
pub const SPECIES_MATCH_MIN_LCBS: usize = 10;
pub const SPECIES_MATCH_FEW_LCBS: usize = 50; //below this many found LCBs...
pub const SPECIES_MATCH_FEW_FRACTION: f64 = 90.0; //...this % must pass
pub const NO_MATCH: &str = "NA";

//SPECIES CHOICE (whole db)
pub const SPECIES_IDENTITY: f64 = 95.0; //alignments counted towards a candidate's core coverage
pub const SPECIES_CANDIDATES: usize = 5; //best-covered candidates verified
pub const SPECIES_CANDIDATE_FRACTION: f64 = 0.5; //...plus any with this fraction of the best coverage (max 2x)
pub const SPECIES_SHARED_SEQUENCE: f64 = 0.5; //candidates on the same assembly bases compete for the species
pub const SPECIES_GENUS_CANDIDATES: usize = 10; //more of the same genera, verified without a confident match
pub const SPECIES_CONFIDENT_MATCH: f64 = 98.0;

//CONTAMINATION
pub const CONTIG_MIN_ALIGNED: usize = 1_000; //aligned bp for a contig to be assigned to a species
pub const FOREIGN_IDENTITY: f64 = 95.0;
pub const DEFAULT_CALL_BREADTH: f64 = 1.0; //min % of a foreign species' diagnostic core to call it
pub const DEFAULT_CALL_LCBS: usize = 10; //min LCBs with CALL_LCB_BP covered to call it
pub const CALL_LCB_BP: usize = 500;
pub const MIN_DIAGNOSTIC_BP: usize = 10_000; //less diagnostic core: cannot be told apart from the target
pub const REDUNDANT_IDENTITY_MIN: f64 = 0.5; //second-copy identity reported above this % redundancy

//REPORT FLAGS
pub const LENGTH_FLAG_SLACK: f64 = 0.1; //'long': assembly > longest build genome + this x median
pub const DIVERGENCE_FLAG_MARGIN: f64 = 0.5; //'high': median divergence > the species' own genomes' + this
pub const DIVERGENCE_FLAG_FALLBACK: f64 = 2.0; //absolute threshold (%) without calibration
pub const CORE_FRACTION_FLAG_MIN_COMPLETENESS: f64 = 50.0; //core fraction flagged only at >= this completeness
