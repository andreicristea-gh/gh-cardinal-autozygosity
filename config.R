# =============================================================================
# Configuration: the only file with paths.
#
# Edit the paths below to point to the files in your Genes & Health Trusted
# Research Environment (TRE). Every script starts with source("config.R"), so
# run the scripts from the repository root, e.g.
#   Rscript R/01_donor_table.R
# =============================================================================

TRE_LIBRARY <- "/path/to/genesandhealth/library"            # G&H library folder (release files)
CALLSETS    <- "/path/to/consortium/Callsets"               # G&H consortium exome callsets
CARDINAL    <- "/path/to/CARDINAL"                          # Cardinal single-cell project files
WORK        <- "/path/to/your/project/folder"               # your own folder in the TRE

OUT_DIR <- file.path(WORK, "results")                       # intermediate and final results
FIG_DIR <- file.path(WORK, "results", "figures")            # figures
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

ex55 <- file.path(CALLSETS, "2024_05_55kCallset/release_2024-OCT-08/all_transcripts")
gsa  <- file.path(TRE_LIBRARY, "GSAv3EAMD")

cfg <- list(
  plink2 = "plink2",   # path to the plink2 executable if not on the PATH

  # ---- Genotyping array (GSA) ----------------------------------------------
  array_bfile_44k        = file.path(gsa, "Jul2021_44k_TOPMED-r2_Imputation_b38/2021_07__GNH__GSAv3EAMD__SubProj1to12__ClusterFile4__PostQC__ValidNHSonly__withEthnicOutliers"),
  array_covariates_51k   = file.path(gsa, "Jan2024_51k_TOPMED-r3_Imputation_b38/GNH.51170.noEthnicOutliers.covariates.20PCs.tab"),
  imputed_pgen_51k       = file.path(gsa, "Oct2023_51k_TOPMED-r2_Imputation_b38/chrALLincX.dose.merged_INFO0.3_MAF0.00001_F_MISSING0.2_mac10_51176samples"),
  consortium_roh_dir     = file.path(gsa, "Oct2023_51k_TOPMED-r2_Imputation_b38/FROH"),
  consortium_roh_segments = file.path(gsa, "Oct2023_51k_TOPMED-r2_Imputation_b38/FROH/GNH.51176.FROH.hom"),
  consortium_roh_donors  = file.path(gsa, "Oct2023_51k_TOPMED-r2_Imputation_b38/FROH/GNH.51176.FROH.hom.indiv"),

  # Chapter II ROH call (PLINK --homozyg) and genome-wide PCA (PLINK --pca), run in the TRE
  plink_roh_segments     = file.path(WORK, "FROH/homozyg_results.hom"),
  plink_roh_donors       = file.path(WORK, "FROH/homozyg_results.hom.indiv"),
  array_pca_eigenvec     = file.path(WORK, "IBD_analysis/ibd_pca_output.eigenvec"),
  donor_table            = file.path(WORK, "ind_data_complete.csv"),   # written by 01_donor_table.R

  # ---- Exomes ----------------------------------------------------------------
  exome_pgen_54k         = file.path(CALLSETS, "2024_03_54kCallset/chr1..22X_hard_filters_54116individuals.stringent.tidiedmore.vep"),
  exome_population_pca_54k = file.path(CALLSETS, "2024_03_54kCallset/populationPCA_54K.tsv"),
  lof_genotypes_54k      = file.path(CALLSETS, "2024_03_54kCallset/LoF_gts_info_vep_AF1pc_FROH.txt"),
  all_lofs_55k           = file.path(ex55, "all_LoFs_chr1-X_MANE.txt"),
  missense_homs_55k      = file.path(ex55, "missense_55k_AF1pc_by_sample_MANE_FROH_Homs.txt"),
  exome_covariates_55k   = file.path(ex55, "covariates_WES-55273_withEthnicity_GNHonly_MAFgt0.01.txt"),
  exome_population_55k   = file.path(ex55, "population_55K.tsv"),
  exome_pca_1000g_55k    = file.path(ex55, "PCA_1000G+GNH_MAFgt0.01_WES55K.txt"),
  exome_pca_gnh_55k      = file.path(ex55, "PCA_GNHonly_MAFgt0.01_WES55k.txt"),
  reference_files_dir    = file.path(CALLSETS, "../reference_files"),   # Twist targets, Broad exome calling regions

  # pLoF genotypes called in-house (variant, sample, genotype) and the resulting table
  lof_produced_genotypes = file.path(WORK, "lof_analysis/produced_vars.txt"),
  lof_formatted_info     = file.path(WORK, "lof_analysis/lof_vars_formatted_info.csv"),
  lofs_complete          = file.path(WORK, "lof_analysis/lofs_complete.csv"),   # written by 05_variant_tables.R

  # ---- Phenotypes and linkage ------------------------------------------------
  id_linkage             = file.path(TRE_LIBRARY, "2025_02_10__MegaLinkage_forTRE.csv"),
  questionnaire          = file.path(TRE_LIBRARY, "phenotypes_rawdata/QMUL__Stage1Questionnaire/2024_04_30__S1QST_redacted.tab"),
  questionnaire_2025     = file.path(TRE_LIBRARY, "phenotypes_rawdata/QMUL__Stage1Questionnaire/2025_04_25__S1QSTredacted.csv"),
  lab_collector          = file.path(TRE_LIBRARY, "phenotypes_rawdata/QMUL__Stage1LabCollector/Stage1LabCollector_2024-04-26.tab"),
  ehr_long_format        = file.path(CARDINAL, "disease/cardinal_gh_binary_traits_v008_all_diseases_long_format.tsv"),
  ehr_disease_info       = file.path(CARDINAL, "disease/dt_info_disease.tsv"),

  # ---- Cardinal -----------------------------------------------------------
  cardinal_master_table  = file.path(CARDINAL, "v1_master_table.tsv"),
  cell_counts            = file.path(CARDINAL, "absolute_cell_counts.tsv"),   # donor, cell type, absolute count

  # ---- External references ---------------------------------------------------
  gnomad_constraint      = file.path(WORK, "reference/gnomad.v4.1.constraint_metrics.tsv"),
  reference_panels_dir   = file.path(WORK, "reference_panels")   # 1000 Genomes and HGDP+1KG PLINK sets, ref_labels.tsv
)
