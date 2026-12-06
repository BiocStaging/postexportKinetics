# Assisted-by: Claude Code (Anthropic)
# =============================================================================
# Generation script of data/mesc_gse256335.rda, the real-data example of
# postexportKinetics: a layout-A SummarizedExperiment with 58 retained-intron
# events from mouse embryonic stem cells (GSE256335; Steinbrecht et al. 2024,
# Mol Syst Biol), flavopiridol transcriptional shutoff at time 0, nuclear and
# cytosolic fractions, 0, 30, 60, 120 and 240 min, 3 replicates.
#
# Events:
#   - "candidate": the 28 events at FDR < 0.10 in the final analysis of the
#     article (Faretra et al. 2026, Bioinformatics 42(12):btag833);
#   - "control": 30 matched negative-control events chosen for an
#     experimental validation (two per candidate gene, matched on coverage,
#     intron length and cytoplasmic inclusion at time 0; p > 0.5 in every
#     analysis variant; genes without nested small RNAs and without any event
#     at p < 0.05).
#
# Values: the normalised rMATS junction counts of the article
# (real_datasets/GSE256335/gse256335_mouse_normalized.csv, library-size
# normalisation), converted to the four states exactly as in the frozen
# script real_datasets/GSE256335/gen_RMATS_table.r: inclusion = unprocessed
# (N, C), skipping = processed (N_s, C_s), nuc = nucleus, cyt = cytosol;
# counts summed by event, time, replicate and state.
#
# Usage (from the package source root; needs data.table):
#   FROZEN=$(tools/frozen/export_frozen.sh)
#   Rscript inst/scripts/make_mesc_gse256335.R "$FROZEN" data
# The frozen snapshot is the manuscript repository at tag
# manuscript-revision-v1.0 (https://github.com/bioinformatics-sannio/
# postexport-kinetics, doi:10.5281/zenodo.22944109).
# =============================================================================

suppressMessages({
    library(data.table)
    library(SummarizedExperiment)
})

args <- commandArgs(trailingOnly = TRUE)
snap <- normalizePath(args[1], mustWork = TRUE)
out_dir <- if (length(args) > 1L) args[2] else tempdir()

ref_tab <- fread(file.path(snap, "real_datasets", "final_real_data_audit",
                           "final_mesc_FDR10_events.tsv"))

# Negative controls: event key gene:chr:strand:upES:upEE:dnES:dnEE (gene id
# without version) and gene symbol.
controls <- data.table(
    symbol = c("Ilf3", "Gm19705", "Setdb1", "Vps28", "Pkmyt1", "Naa40",
               "S100pbp", "Htra2", "Nkiras2", "Adamts10", "Pan2", "Ppp2r3d",
               "Ice1", "Cfap20", "Osbpl1a", "Chd2", "Smox", "Trmt61a",
               "Hnrnpc", "Brd9", "Cenpn", "Acad9", "Smarcal1", "Cep120",
               "9430015G10Rik", "Hras", "Med4", "Arfrp1", "Skp2", "Slc30a9"),
    event_key = c(
        "ENSMUSG00000032178:chr9:+:21309265:21309432:21310409:21310546",
        "ENSMUSG00000097113:chr1:+:136609207:136609300:136610240:136610465",
        "ENSMUSG00000015697:chr3:-:95244460:95244576:95245657:95246343",
        "ENSMUSG00000115987:chr15:-:76507371:76507694:76508286:76508375",
        "ENSMUSG00000023908:chr17:+:23951311:23951798:23952797:23953290",
        "ENSMUSG00000024764:chr19:-:7211469:7211521:7212428:7212523",
        "ENSMUSG00000040928:chr4:-:129075760:129075893:129076125:129076325",
        "ENSMUSG00000068329:chr6:-:83029679:83029707:83030019:83030051",
        "ENSMUSG00000017837:chr11:+:100515769:100515842:100515935:100516010",
        "ENSMUSG00000024299:chr17:+:33757042:33757147:33757238:33757384",
        "ENSMUSG00000005682:chr10:+:128149010:128149129:128149484:128149612",
        "ENSMUSG00000093803:chr9:+:124198704:124198778:124199152:124199238",
        "ENSMUSG00000034525:chr13:-:70767104:70767180:70768777:70768888",
        "ENSMUSG00000031796:chr8:-:96149411:96149522:96151245:96151324",
        "ENSMUSG00000044252:chr18:-:12888385:12889152:12889245:12889364",
        "ENSMUSG00000078671:chr7:-:73091334:73091427:73091517:73091547",
        "ENSMUSG00000027333:chr2:+:131362332:131362566:131362975:131363091",
        "ENSMUSG00000060950:chr12:+:111644539:111644734:111645037:111645396",
        "ENSMUSG00000060373:chr14:-:52335472:52335497:52335773:52336001",
        "ENSMUSG00000057649:chr13:+:74090063:74090173:74090813:74090925",
        "ENSMUSG00000031756:chr8:+:117662933:117662990:117663901:117664013",
        "ENSMUSG00000027710:chr3:+:36141909:36141948:36142637:36142763",
        "ENSMUSG00000039354:chr1:+:72650454:72650594:72651968:72652183",
        "ENSMUSG00000048799:chr18:-:53856155:53856377:53857426:53857653",
        "ENSMUSG00000059939:chr4:+:156208433:156208458:156208549:156208579",
        "ENSMUSG00000025499:chr7:-:140770843:140771140:140771255:140771380",
        "ENSMUSG00000022109:chr14:+:73754076:73754162:73754647:73754778",
        "ENSMUSG00000038671:chr2:-:181002794:181002864:181003184:181003265",
        "ENSMUSG00000054115:chr15:-:9112073:9113955:9116948:9117055",
        "ENSMUSG00000029221:chr5:+:67499437:67499572:67501873:67501912"))

d <- fread(file.path(snap, "real_datasets", "GSE256335",
                     "gse256335_mouse_normalized.csv"))
d[, event := paste(gene, chr, strand, upstreamES, upstreamEE, downstreamES,
                   downstreamEE, sep = ":")]
d[, event_key := sub("\\.[0-9]+:", ":", event)]
cand <- data.table(event = ref_tab$event_final, symbol = ref_tab$gene_final,
                   role = "candidate", p_article = ref_tab$p_final,
                   q_article = ref_tab$q_final,
                   sigma_c_article = ref_tab$sigma_c_final)
ctrl_events <- unique(d[event_key %in% controls$event_key,
                         .(event, event_key)])
stopifnot(nrow(ctrl_events) == nrow(controls))
ctrl <- data.table(event = ctrl_events$event,
                   symbol = controls$symbol[match(ctrl_events$event_key,
                                                  controls$event_key)],
                   role = "control", p_article = NA_real_,
                   q_article = NA_real_, sigma_c_article = NA_real_)
ctrl <- ctrl[match(controls$event_key, ctrl_events$event_key)]
ev_tab <- rbind(cand, ctrl)

# Frozen conversion (gen_RMATS_table.r).
d <- d[event %in% ev_tab$event]
d[, time := as.numeric(sub("_", ".", sub("^t", "", timepoint)))]
d[, replicate := as.integer(sub("^r", "", replicate))]
d[, State := fifelse(compartment == "nuc" & version == "inclusion", "N",
             fifelse(compartment == "nuc" & version == "skipping", "N_s",
             fifelse(compartment == "cyt" & version == "inclusion", "C",
             fifelse(compartment == "cyt" & version == "skipping", "C_s",
                     NA_character_))))]
agg <- d[!is.na(State), .(Value = sum(count, na.rm = TRUE)),
         by = .(event, time, replicate, State)]
wide <- dcast(agg, event + time + replicate ~ State, value.var = "Value",
              fill = 0)

samples <- unique(wide[, .(time, replicate)])
setorder(samples, time, replicate)
sample_id <- sprintf("t%g_r%d", samples$time, samples$replicate)
state_matrix <- function(state) {
    m <- matrix(NA_real_, nrow(ev_tab), nrow(samples),
                dimnames = list(ev_tab$event, sample_id))
    i <- match(wide$event, ev_tab$event)
    j <- match(paste(wide$time, wide$replicate),
               paste(samples$time, samples$replicate))
    m[cbind(i, j)] <- wide[[state]]
    m
}
assays <- lapply(c(N = "N", N_s = "N_s", C = "C", C_s = "C_s"), state_matrix)
stopifnot(!anyNA(unlist(assays)))

parts <- tstrsplit(ev_tab$event, ":", fixed = TRUE)
row_data <- DataFrame(
    symbol = ev_tab$symbol,
    gene_id = parts[[1]],
    chr = parts[[2]],
    strand = parts[[3]],
    intron_start = as.integer(parts[[5]]) + 1L,
    intron_end = as.integer(parts[[6]]) - 1L,
    role = ev_tab$role,
    p_article = ev_tab$p_article,
    q_article = ev_tab$q_article,
    sigma_c_article = ev_tab$sigma_c_article,
    row.names = ev_tab$event)

mesc_gse256335 <- SummarizedExperiment(
    assays = assays,
    rowData = row_data,
    colData = DataFrame(time = samples$time, replicate = samples$replicate,
                        row.names = sample_id),
    metadata = list(
        source = paste("GSE256335 (Steinbrecht et al. 2024, Mol Syst Biol);",
                       "normalised rMATS junction counts of Faretra et al.",
                       "2026, Bioinformatics 42(12):btag833"),
        time_unit = "min",
        t_star = 0,
        intervention = "flavopiridol at time 0 (transcriptional shutoff)",
        normalisation = "library size, as in the article",
        # Nuclear contamination of the cytosolic fraction: cytosol / nucleus
        # ratio of the chromatin-bound lncRNA Kcnq1ot1 at each time, in the
        # units of this table (from the fraction-purity analysis of the
        # wet-lab validation plan, 2026-10).
        kappa_kcnq1ot1 = c(`0` = 0.00645, `30` = 0.00706, `60` = 0.0171,
                           `120` = 0.0254, `240` = 0.0414),
        script = "inst/scripts/make_mesc_gse256335.R"))

save(mesc_gse256335, file = file.path(out_dir, "mesc_gse256335.rda"),
     compress = "xz")
cat("Wrote", file.path(out_dir, "mesc_gse256335.rda"), "\n")
