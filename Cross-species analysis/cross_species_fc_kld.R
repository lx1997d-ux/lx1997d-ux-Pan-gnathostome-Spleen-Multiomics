#!/usr/bin/env Rscript
# Fold-change profiles, pairwise KLD comparisons and shared-gene violins.

usage <- function() {
    cat(paste0(
        'Usage:\n',
        '  Rscript cross_species_fc_kld.R fc INPUT.rds SPECIES OUTPUT.tsv\n',
        '  Rscript cross_species_fc_kld.R kld SP1 SP2 FC1.tsv FC2.tsv ORTHOLOGS HELPER_DIR OUT_DIR [QUANTILE]\n',
        '  Rscript cross_species_fc_kld.R violin MERGED.tsv CELLTYPES SP1 SP2 HELPER_DIR OUT_DIR\n',
        'CELLTYPES: comma-separated species-prefixed cell-type names.\n',
        'HELPER_DIR: original metacell_downstream_functions directory.\n'
    ))
}

read_fc <- function(path) {
    x <- read.table(path, header = TRUE, sep = '\t', row.names = 1,
                    check.names = FALSE, quote = '', comment.char = '')
    x <- as.matrix(x)
    if (!is.numeric(x) || !all(is.finite(x)) || any(x < 0) ||
        anyDuplicated(rownames(x)) || anyDuplicated(colnames(x))) {
        stop('FC matrices must contain finite nonnegative values and unique gene/cell-type labels.')
    }
    x
}

write_tsv <- function(x, path, row.names = TRUE) {
    write.table(x, path, sep = '\t', quote = FALSE, row.names = row.names,
                col.names = TRUE)
}

# Original geometric-mean expression profile and regularized fold change.
run_fc <- function(input, species, output) {
    suppressPackageStartupMessages(library(Seurat))
    object <- readRDS(input)
    if (utils::packageVersion('SeuratObject') >= '5.0.0') {
        counts <- GetAssayData(object, assay = 'RNA', layer = 'counts')
    } else {
        counts <- GetAssayData(object, assay = 'RNA', slot = 'counts')
    }
    celltype <- droplevels(factor(Idents(object)[colnames(counts)]))
    if (anyNA(celltype) || nlevels(celltype) < 2L) stop('At least two annotated cell types are required.')
    # The original implementation converts counts to a dense matrix.
    mtx <- as.matrix(counts)
    ct_geomean <- t(apply(mtx, 1, function(x) {
        tapply(x, celltype, function(y) exp(mean(log(1 + y))) - 1)
    }))
    ct_meansize <- tapply(colSums(mtx), celltype, mean)
    if (any(!is.finite(ct_meansize)) || any(ct_meansize <= 0)) stop('Invalid mean cell library size.')
    stopifnot(identical(colnames(ct_geomean), names(ct_meansize)))
    ideal_cell_size <- min(1000, median(ct_meansize))
    g_fp <- sweep(ct_geomean, 2, ct_meansize, '/') * ideal_cell_size
    fp_reg <- 0.05
    g_fp_object <- sweep(fp_reg + g_fp, 1, apply(fp_reg + g_fp, 1, median), '/')
    colnames(g_fp_object) <- paste(species, colnames(g_fp_object), sep = '_')
    dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
    write_tsv(g_fp_object, output)
}

# Retain the external implementations used by the original analysis.
load_helpers <- function(directory, required) {
    if (!dir.exists(directory)) stop('Supply the original metacell_downstream_functions directory.')
    files <- list.files(directory, pattern = '\\.[Rr]$', full.names = TRUE)
    if (!length(files)) stop('No R helper scripts found in the supplied directory.')
    for (file in files) sys.source(file, envir = .GlobalEnv)
    missing <- required[!vapply(required, exists, logical(1), mode = 'function', inherits = TRUE)]
    if (length(missing)) stop('Missing original helper functions: ', paste(missing, collapse = ', '))
}

run_kld <- function(sp1, sp2, fc1, fc2, orthologs, helpers, out, quantile = 0.80) {
    suppressPackageStartupMessages({
        library(data.table)
        library(stringr)
        library(ape)
        library(tidytree)
        library(treeio)
        library(dendextend)
        library(phangorn)
        library(phytools)
        library(ComplexHeatmap)
        library(eulerr)
        library(ggplot2)
        library(circlize)
    })
    if (!is.finite(quantile) || quantile < 0 || quantile > 1) stop('Invalid KLD quantile.')
    if (sp1 == sp2) stop('Two distinct species are required.')
    load_helpers(helpers, c('csps_create_crossspecies_object', 'calcKLD', 'csps_plot_chord_diagram'))
    m1 <- read_fc(fc1)
    m2 <- read_fc(fc2)
    if (!all(startsWith(colnames(m1), paste0(sp1, '_'))) ||
        !all(startsWith(colnames(m2), paste0(sp2, '_')))) stop('FC column prefixes do not match the species IDs.')
    if (!file.exists(orthologs)) stop('Missing one-to-one ortholog table.')
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    plotdir <- file.path(out, 'circos')
    dir.create(plotdir, showWarnings = FALSE)
    sp <- paste(sp1, sp2, sep = '_')
    csps <- csps_create_crossspecies_object(
        sp1_fp_fn = fc1, sp2_fp_fn = fc2, OG_pairs_fn = orthologs,
        sp_names = paste0(c(sp1, sp2), '_'), make_sp_colnames = FALSE,
        quant_norm = TRUE, one2one = TRUE
    )
    mc_fp <- csps$merged
    write_tsv(mc_fp, file.path(out, paste0(sp, '_merged_FC.tsv')))
    kld <- calcKLD(mc_fp)$mat
    kld <- kld[sort(rownames(kld)), sort(colnames(kld)), drop = FALSE]
    write_tsv(kld, file.path(out, paste0(sp, '_KLD.tsv')))
    saveRDS(kld, file.path(out, paste0(sp, '_ct_kld.RDS')))

    sectors.order <- c(colnames(m1), colnames(m2))
    sectors.groups <- setNames(rep(c(sp1, sp2), c(ncol(m1), ncol(m2))), sectors.order)
    sectors.labels <- setNames(sub('^[^_]+_', '', sectors.order), sectors.order)
    sectors.colors <- setNames(c(rainbow(ncol(m1)), rainbow(ncol(m2))), sectors.order)
    if (!all(sectors.order %in% rownames(kld)) || !all(sectors.order %in% colnames(kld))) {
        stop('KLD matrix labels do not match the FC cell-type labels.')
    }
    spfullnames <- c(CP = 'Chiloscyllium plagiosum', PA = 'Protopterus annectens',
                     MA = 'Megalops atlanticus', GR = 'Lepisosteus oculatus',
                     PI = 'Pig', MK = 'Macaca mulatta', GG = 'Gallus gallus', XL = 'Xenopus laevis')
    for (s in c(sp1, sp2)) if (!s %in% names(spfullnames)) spfullnames[s] <- s
    csps_plot_chord_diagram(
        mat = kld, sp = c(sp1, sp2), revert = TRUE,
        threshold = NULL, threshold.quantile = quantile,
        regularize.values = FALSE, scale.values = TRUE, reg.param = 1,
        save.plot = TRUE, save.data = TRUE, sectors.colors = sectors.colors,
        outdir = plotdir, name.suffix = paste0('ct_kld_', quantile),
        width = 9.5, height = 9.5, sectors.order = sectors.order,
        sectors.labels = sectors.labels, sectors.groups = sectors.groups,
        sectors.groups.labels = spfullnames, start.degree = 0, big.gap = 5,
        annotation.track = TRUE, annotation.names = TRUE,
        sector.groups.padding = c(0.1, 0, 2.3, 0), self.links = FALSE,
        sector.text.cex = 0.38, sector.groups.col = 'gray98',
        sector.groups.border = 'gray88', sector.groups.text.cex = 0.68,
        sector.groups.text.vjust = -6
    )
    circlize::circos.clear()
}

run_violin <- function(merged, selected, sp1, sp2, helpers, out) {
    suppressPackageStartupMessages({
        library(data.table)
        library(stringr)
        library(ggplot2)
        library(rstatix)
        library(ggpubr)
    })
    load_helpers(helpers, 'commonGenes')
    mc_fp <- read_fc(merged)
    ct <- unique(trimws(strsplit(selected, ',', fixed = TRUE)[[1]]))
    if (!length(ct) || !all(ct %in% colnames(mc_fp))) stop('Selected cell-type columns not found.')
    species_order <- c(sp1, sp2)
    if (sp1 == sp2 || !all(sub('_.*$', '', colnames(mc_fp)) %in% species_order)) {
        stop('The merged FC matrix must contain only the two named species.')
    }
    if (!all(species_order %in% sub('_.*$', '', ct))) stop('Select at least one cell type per species.')
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    prefix <- file.path(out, paste(sp1, sp2, sep = '_'))
    cgenes <- commonGenes(
        mc_fp, cols = ct, feature_in_thrs = 1.1, feature_out_thrs = 100,
        method = 'absolute', methodbg = 'absolute', abs_leakyness = 0, abs_leakynessbg = 0
    )
    genes <- cgenes$genes_in
    writeLines(as.character(genes), paste0(prefix, '_outgenes.txt'))
    if (!length(genes)) stop('No shared genes satisfy the original thresholds.')
    dt <- melt(as.data.table(mc_fp, keep.rownames = 'gene'), id.vars = 'gene',
               variable.name = 'cell_type', value.name = 'fc')
    dt <- dt[gene %in% genes]
    dt[, species := sub('_.*$', '', as.character(cell_type))]
    dt[, selected_cell_type := ifelse(cell_type %in% ct, as.character(cell_type), 'other')]
    dt <- dt[, .(fc = mean(fc)), by = .(gene, selected_cell_type, species)]
    dt[, cell_type := selected_cell_type]
    # Ensure both groups contain the same genes, in the same order.
    for (sp in species_order) {
        bg <- dt[species == sp & selected_cell_type == 'other', sort(gene)]
        if (!length(bg)) stop('No background cell types for ', sp)
        for (target in ct[startsWith(ct, paste0(sp, '_'))]) {
            fg <- dt[species == sp & selected_cell_type == target, sort(gene)]
            if (!identical(fg, bg)) stop('Gene pairing differs between target and background.')
        }
    }
    setorder(dt, species, selected_cell_type, gene)
    # Original code uses a paired sign test, not a Wilcoxon signed-rank test.
    # This discrepancy with the manuscript requires author verification.
    warning('Using original pairwise_sign_test; this is not the manuscript-described paired Wilcoxon test.')
    st <- dt[, rstatix::pairwise_sign_test(data = .SD, formula = fc ~ cell_type,
                                          ref.group = 'other'), by = species]
    write_tsv(st, paste0(prefix, '_sign_test.tsv'), row.names = FALSE)
    write_tsv(dt, paste0(prefix, '_violin_values.tsv'), row.names = FALSE)
    dt[, species := factor(species, levels = species_order)]
    st[, species := factor(species, levels = species_order)]
    dt[, selected_cell_type := factor(selected_cell_type, levels = c(ct, 'other'))]
    dt[, fc := pmin(fc, 5)]
    st[, y := 5.5]
    labels <- setNames(sub('^[^_]+_', '', c(ct, 'other')), c(ct, 'other'))
    palette <- setNames(c(rep(c('red', 'blue'), length.out = length(ct)), 'gray60'), c(ct, 'other'))
    p <- ggplot(dt, aes(selected_cell_type, fc, color = selected_cell_type)) +
        facet_grid(. ~ species, scales = 'free_x', space = 'free_x', switch = 'x', drop = TRUE) +
        geom_jitter(size = 2, alpha = 0.8, width = 0.4) +
        geom_violin(alpha = 0, linewidth = 0.3) +
        scale_x_discrete(labels = labels) + scale_color_manual(values = palette) +
        theme_bw(base_size = 15) + theme(legend.position = 'none') +
        labs(x = NULL, y = 'gene fold change', title = paste(ct, collapse = ' ')) +
        ggpubr::stat_pvalue_manual(st, label = 'p.adj', y.position = 'y',
                                  step.increase = 0.1, step.group.by = 'species', tip.length = 0)
    ggsave(paste0(prefix, '.vln.pdf'), p, width = 8, height = 6)
}

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) || args[1] %in% c('-h', '--help')) {
    usage()
} else if (args[1] == 'fc' && length(args) == 4L) {
    run_fc(args[2], args[3], args[4])
} else if (args[1] == 'kld' && length(args) %in% c(8L, 9L)) {
    q <- if (length(args) == 9L) as.numeric(args[9]) else 0.80
    run_kld(args[2], args[3], args[4], args[5], args[6], args[7], args[8], q)
} else if (args[1] == 'violin' && length(args) == 7L) {
    run_violin(args[2], args[3], args[4], args[5], args[6], args[7])
} else {
    usage()
    stop('Invalid command or arguments.')
}
