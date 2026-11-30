#!/usr/bin/env Rscript
# Single-cell analysis and visualization for pan-gnathostome spleen multi-omics.
# Run one module at a time on processed Seurat objects. See --help.
# Figure assignments refer to the relevant plot types, not complete figure panels.
# Seurat v5; Monocle3 v1.2.9 (as reported in Supplementary Methods).
# The separate Monocle2, RCTD, SAMap, metabolism and IGH workflows are not included.

suppressPackageStartupMessages({
    library(Seurat)
    library(ggplot2)
    library(dplyr)
})

# ---- Shared utilities ----

base_colors <- c('dodgerblue2', '#E31A1C', 'green4', '#6A3D9A', '#FF7F00', 'black', 'gold1',
                 'skyblue2', '#FB9A99', 'palegreen2', '#CAB2D6', '#FDBF6F', 'gray70', 'khaki2',
                 'maroon', 'orchid1', 'deeppink1', 'blue1', 'steelblue4', 'darkturquoise',
                 'green1', 'yellow4', 'yellow3', 'darkorange4', 'brown')

palette <- function(n) {
    if (n <= length(base_colors)) return(base_colors[seq_len(n)])
    info <- RColorBrewer::brewer.pal.info
    info <- info[info$category == 'qual', , drop = FALSE]
    cols <- unique(unlist(mapply(RColorBrewer::brewer.pal, info$maxcolors, rownames(info))))
    if (n <= length(cols)) return(cols[seq_len(n)])
    grDevices::colorRampPalette(rev(RColorBrewer::brewer.pal(11, 'Spectral')))(n)
}

write_tsv <- function(x, path, row_names = FALSE) {
    write.table(x, path, sep = '\t', quote = FALSE, row.names = row_names, col.names = if (row_names) NA else TRUE)
}

save_plot <- function(p, path, width = 7, height = 7) {
    ggsave(path, plot = p, width = width, height = height, device = grDevices::pdf)
}

metadata <- function(a, fields) {
    if (!all(fields %in% colnames(a[[]]))) stop('Missing metadata: ', paste(setdiff(fields, colnames(a[[]])), collapse = ', '))
    m <- a[[]][, fields, drop = FALSE]
    if (anyNA(m) || any(vapply(m, function(x) any(!nzchar(as.character(x))), logical(1)))) {
        stop('Missing or empty metadata labels in: ', paste(fields, collapse = ', '))
    }
    m
}

set_identity <- function(a, group = 'celltype') {
    if (group != 'ident') Idents(a) <- metadata(a, group)[[group]]
    a
}

read_genes <- function(path, a) {
    genes <- unique(trimws(readLines(path, warn = FALSE)))
    genes <- genes[nzchar(genes)]
    missing <- setdiff(genes, rownames(a[['RNA']]))
    if (length(missing)) warning('Genes absent from RNA assay: ', paste(missing, collapse = ', '))
    genes <- intersect(genes, rownames(a[['RNA']]))
    if (!length(genes)) stop('No requested genes found.')
    genes
}

rna_object <- function(a) {
    DefaultAssay(a) <- 'RNA'
    if (inherits(a[['RNA']], 'Assay5')) a <- JoinLayers(a, assay = 'RNA')
    a
}

require_umap <- function(a) {
    if (!'umap' %in% Reductions(a)) stop('Input object must contain a UMAP reduction.')
}

# ---- 1. Seurat clustering and Harmony integration ----
# Figs. 1, 2, 3, 5 and S11: clustering of processed spleen datasets.
# Start from already QC-filtered singlets; this script does not perform doublet removal.
# Defaults follow the manuscript: 3,000 HVGs, 30 PCs and resolution 0.5.
# Use --dims=10 to reproduce the setting in the original single_Seurat.R example.

cluster_cells <- function(a, out, dims = 30L, resolution = 0.5, batch = NULL, subset_ids = NULL) {
    if (!is.null(subset_ids)) a <- subset(a, idents = subset_ids)
    a <- rna_object(a)
    if (!is.null(batch)) metadata(a, batch)
    a <- NormalizeData(a)
    a <- FindVariableFeatures(a, nfeatures = 3000)
    a <- ScaleData(a)
    a <- RunPCA(a, npcs = max(30L, dims), verbose = FALSE)
    reduction <- 'pca'
    if (!is.null(batch)) {
        a <- harmony::RunHarmony(a, group.by.vars = batch)
        reduction <- 'harmony'
    }
    a <- FindNeighbors(a, reduction = reduction, dims = seq_len(dims))
    a <- FindClusters(a, resolution = resolution)
    a <- RunUMAP(a, reduction = reduction, dims = seq_len(dims))
    saveRDS(a, file.path(out, 'clustered.rds'))
    plot_umap(a, out, group = 'seurat_clusters', split = batch)
    if (!is.null(batch)) {
        plot_composition(a, out, group = batch, celltype = 'seurat_clusters', prefix = 'cluster_by_batch')
        plot_composition(a, out, group = 'seurat_clusters', celltype = batch, prefix = 'batch_by_cluster')
    }
    invisible(a)
}

# ---- 2. UMAP ----
# Figs. 1C, 2A, 3A, 5C/I and S11A: within-object UMAP visualization.
# Cross-species SAMap embeddings must be supplied as precomputed reductions.

plot_umap <- function(a, out, group = 'celltype', split = NULL, reduction = 'umap') {
    if (!reduction %in% Reductions(a)) stop('Missing reduction: ', reduction)
    a <- set_identity(a, group)
    cols <- palette(length(levels(Idents(a))))
    p <- DimPlot(a, reduction = reduction, label = TRUE, label.size = 7,
                 label.box = FALSE, cols = cols) +
        guides(colour = guide_legend(override.aes = list(size = 3), nrow = 15))
    save_plot(p, file.path(out, 'umap.pdf'), 13, 10)
    if (!is.null(split)) {
        metadata(a, split)
        save_plot(DimPlot(a, reduction = reduction, split.by = split, cols = cols),
                  file.path(out, 'umap_split.pdf'), 15, 10)
        save_plot(DimPlot(a, reduction = reduction, group.by = split),
                  file.path(out, 'umap_by_group.pdf'), 15, 10)
    }
}

# ---- 3. FeaturePlot, Nebulosa density and DotPlot ----
# Figs. 2A, 3B, 5D/I/J, S4 and S11B; use the matching species gene IDs.

plot_features <- function(a, genes, out, mode, group = 'celltype', limits = NULL) {
    a <- rna_object(a)
    if (mode == 'dot') {
        a <- set_identity(a, group)
        p <- DotPlot(a, features = genes) + theme_bw() +
            theme(panel.grid = element_blank(), axis.text.x = element_text(hjust = 1, angle = 30)) +
            labs(x = NULL, y = NULL) + guides(size = guide_legend(order = 3)) +
            scale_color_gradientn(colours = c('#330066', '#336699', '#66CC66', '#FFCC33'))
        save_plot(p, file.path(out, 'dotplot.pdf'), 15, 6)
        return(invisible(NULL))
    }
    require_umap(a)
    pdf(file.path(out, paste0(mode, '.pdf')), width = 7, height = 7)
    on.exit(dev.off(), add = TRUE)
    for (gene in genes) {
        if (mode == 'feature') {
            p <- FeaturePlot(a, features = gene, reduction = 'umap', order = TRUE,
                             cols = c('#B4D8E5', '#F0CDA9', '#D12E23'))
        } else {
            p <- Nebulosa::plot_density(a, features = gene, reduction = 'umap', size = 0.5)
            if (!is.null(limits)) {
                p <- p + scale_color_viridis_c(limits = limits, oob = scales::squish, option = 'magma')
            }
        }
        print(p)
    }
}

# ---- 4. Marker genes and cell-level heatmaps ----
# Wilcoxon rank-sum test; 0.20 thresholds for the subtype heatmap source script.
# Use 0.25 for cell-type marker analyses (Supplementary Data 3 and 6).
# Retain the original top_n tie behavior and unmodified gene identifiers.

marker_heatmaps <- function(a, out, group = 'celltype', min_pct = 0.20, logfc = 0.20) {
    a <- set_identity(rna_object(a), group)
    markers <- FindAllMarkers(a, only.pos = TRUE, min.pct = min_pct,
                              logfc.threshold = logfc, test.use = 'wilcox')
    if (!nrow(markers)) stop('No marker genes detected.')
    write_tsv(markers, file.path(out, 'markers.tsv'))
    write_tsv(markers[!is.na(markers$p_val_adj) & markers$p_val_adj <= 0.05, , drop = FALSE],
              file.path(out, 'markers_adjusted_p05.tsv'))
    fc <- intersect(c('avg_log2FC', 'avg_logFC'), names(markers))[1]
    if (is.na(fc)) stop('Marker table has no fold-change column.')
    for (n in c(50L, 20L)) {
        top <- markers %>% group_by(cluster) %>% top_n(n = n, wt = .data[[fc]]) %>% ungroup()
        genes <- unique(as.character(top$gene))
        write_tsv(top, file.path(out, paste0('top', n, '_markers.tsv')))
        a <- ScaleData(a, features = genes, verbose = FALSE)
        p <- DoHeatmap(a, features = genes, size = 8, angle = 0, hjust = 1, assay = 'RNA') +
            scale_fill_gradientn(colors = c('#FEFEFE', '#FEFEFE', '#FEFEFE', '#FEFEFE',
                                            '#FBAB1D', '#EC1C27', '#733E98', '#150D1B'))
        save_plot(p, file.path(out, paste0('top', n, '_heatmap.pdf')), 10, 12)
    }
}

# ---- 5. Average-expression heatmap ----
# Figs. 2A/E, 3A, S4 and selected expression panels: row-wise z-scores.
# Input gene order and identity factor levels determine the plotted order.

average_heatmap <- function(a, genes, out, group = 'celltype') {
    a <- set_identity(rna_object(a), group)
    avg <- AverageExpression(a, assays = 'RNA', features = genes, group.by = 'ident', layer = 'data')$RNA
    avg <- as.matrix(avg[intersect(genes, rownames(avg)), , drop = FALSE])
    if (ncol(avg) < 2L || !nrow(avg)) stop('At least two cell groups and one gene are required.')
    z <- t(scale(t(avg)))
    # Constant-expression genes have undefined z-scores; retain as NA, not as signal.
    z[!is.finite(z)] <- NA_real_
    if (!any(is.finite(z))) stop('No genes with variable mean expression.')
    write_tsv(avg, file.path(out, 'average_expression.tsv'), TRUE)
    write_tsv(z, file.path(out, 'average_expression_zscore.tsv'), TRUE)
    pdf(file.path(out, 'average_heatmap.pdf'), height = 15)
    on.exit(dev.off(), add = TRUE)
    h <- ComplexHeatmap::Heatmap(z, cluster_rows = FALSE, cluster_columns = FALSE,
          show_column_names = TRUE, show_row_names = TRUE,
          col = c('white', 'white', 'white', '#EEEEEE', 'Darkgray', 'Darkgray', 'Darkgray'),
          rect_gp = grid::gpar(col = 'white', lwd = 2), na_col = '#F5F5F5')
    ComplexHeatmap::draw(h)
}

# ---- 6. Cell composition ----
# Figs. 1D and 5H: descriptive composition of recovered cells (not biological replicates).

plot_composition <- function(a, out, group = 'organ1', celltype = 'celltype', prefix = 'proportion') {
    if (group == celltype) stop('Group and cell-type columns must differ.')
    m <- metadata(a, c(group, celltype))
    df <- data.frame(Group = m[[group]], CellType = m[[celltype]])
    tab <- df %>% count(Group, CellType, name = 'n') %>% group_by(Group) %>%
        mutate(total = sum(n), proportion = n / total) %>% ungroup()
    write_tsv(tab, file.path(out, paste0(prefix, '.tsv')))
    p <- ggplot(tab, aes(Group, proportion, fill = CellType)) + geom_col() +
        scale_fill_manual(values = palette(length(unique(tab$CellType)))) +
        scale_y_continuous(labels = scales::percent) +
        theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
        labs(x = group, y = 'Proportion', fill = celltype)
    save_plot(p, file.path(out, paste0(prefix, '.pdf')), 10, 5)
}

# ---- 7. Sample-level cell proportions and Welch tests ----
# Fig. 5E: denominator is all profiled B cells in each sample.
# Supply an already subset B-cell object; include zeros for absent subsets.
# The original box2.R used Wilcoxon; the final legend specifies two-sided Welch tests.
# Comparisons are unadjusted control-vs-challenge tests, as in the stated figure method.

plot_sample_proportions <- function(a, out, sample, group, celltype, control, targets = NULL) {
    if (length(unique(c(sample, group, celltype))) != 3L) stop('Use three distinct metadata columns.')
    m <- metadata(a, c(sample, group, celltype))
    df <- data.frame(Sample = as.character(m[[sample]]), Group = as.character(m[[group]]),
                     CellType = as.character(m[[celltype]]))
    sample_groups <- unique(df[, c('Sample', 'Group')])
    if (anyDuplicated(sample_groups$Sample)) stop('Each biological sample must belong to one group.')
    if (!control %in% sample_groups$Group) stop('Control group not found.')
    groups <- c(control, setdiff(unique(sample_groups$Group), control))
    if (length(groups) < 2L) stop('At least two experimental groups are required.')
    if (any(table(factor(sample_groups$Group, levels = groups)) < 2L)) stop('Welch tests require at least two biological samples per group.')
    if (is.null(targets)) targets <- sort(unique(df$CellType))
    if (!all(targets %in% df$CellType)) stop('Unknown target cell type.')
    counts <- as.data.frame(table(Sample = factor(df$Sample, levels = sample_groups$Sample),
                                  CellType = factor(df$CellType, levels = sort(unique(df$CellType)))), stringsAsFactors = FALSE)
    names(counts)[3] <- 'n'
    tab <- counts %>% group_by(Sample) %>% mutate(total = sum(n), prop = n / total) %>%
        ungroup() %>% left_join(sample_groups, by = 'Sample') %>% filter(CellType %in% targets)
    tab$Group <- factor(tab$Group, levels = groups)
    write_tsv(tab, file.path(out, 'sample_proportions.tsv'))
    tests <- list()
    for (i in seq_along(targets)) {
        target <- targets[i]
        d <- tab[tab$CellType == target, , drop = FALSE]
        res <- do.call(rbind, lapply(groups[-1], function(g) {
            x <- d$prop[d$Group == control]
            y <- d$prop[d$Group == g]
            p <- tryCatch(t.test(x, y, alternative = 'two.sided', var.equal = FALSE)$p.value,
                          error = function(e) NA_real_)
            data.frame(CellType = target, Control = control, Treatment = g, n_control = length(x),
                       n_treatment = length(y), p_value = p)
        }))
        res$label <- ifelse(is.na(res$p_value), 'NA', ifelse(res$p_value < 0.0001, '****',
                     ifelse(res$p_value < 0.001, '***', ifelse(res$p_value < 0.01, '**',
                     ifelse(res$p_value < 0.05, '*', 'ns')))))
        tests[[i]] <- res
        p <- ggplot(d, aes(Group, prop, fill = Group)) +
            geom_boxplot(width = 0.5, outlier.shape = NA) +
            geom_point(position = position_jitter(width = 0.2, height = 0, seed = 1), size = 1, alpha = 0.6) +
            scale_fill_brewer(palette = 'Set1') + theme_minimal() +
            theme(legend.position = 'none', axis.text.x = element_text(angle = 45, hjust = 1)) +
            labs(x = 'Group', y = 'Proportion', title = target)
        valid <- res[!is.na(res$p_value), , drop = FALSE]
        if (nrow(valid)) {
            step <- max(0.03, diff(range(d$prop)) * 0.15)
            p <- p + ggsignif::geom_signif(comparisons = lapply(valid$Treatment, function(g) c(control, g)),
                     annotations = valid$label, y_position = max(d$prop) + step * seq_len(nrow(valid)),
                     vjust = -0.2, textsize = 4, color = 'black')
        }
        save_plot(p, file.path(out, sprintf('sample_proportion_%02d.pdf', i)), 5, 5)
    }
    write_tsv(do.call(rbind, tests), file.path(out, 'welch_tests.tsv'))
}

# ---- 8. Monocle3 trajectory and gene modules ----
# Fig. S11F: LPS and infected B cells, Monocle3 v1.2.9.
# Start from the intended B-cell subset with its existing Seurat UMAP.
# The manuscript reports preprocess_cds(num_dim = 50); preserve the supplied UMAP
# as in the uploaded SeuratWrappers workflow. Root identity must be supplied explicitly.
# The original example used L-SPC from another project; it is not a lungfish B-cell label.
# Monocle2 (Fig. 5G) is a separate workflow.

run_monocle3 <- function(a, out, group, root, cores = 5L) {
    a <- set_identity(rna_object(a), group)
    require_umap(a)
    if (!root %in% as.character(Idents(a))) stop('Root cell identity is absent.')
    a$trajectory_identity <- as.character(Idents(a))
    cds <- SeuratWrappers::as.cell_data_set(a, assay = 'RNA', reductions = 'umap', default.reduction = 'umap')
    cds <- monocle3::preprocess_cds(cds, num_dim = 50)
    cds <- monocle3::cluster_cells(cds, reduction_method = 'UMAP')
    p1 <- monocle3::plot_cells(cds, show_trajectory_graph = FALSE)
    p2 <- monocle3::plot_cells(cds, color_cells_by = 'partition', show_trajectory_graph = FALSE)
    save_plot(patchwork::wrap_plots(p1, p2), file.path(out, 'cluster_partition.pdf'), 12, 6)
    cds <- monocle3::learn_graph(cds)
    save_plot(monocle3::plot_cells(cds, label_groups_by_cluster = FALSE, label_leaves = FALSE,
              label_branch_points = FALSE), file.path(out, 'trajectory.pdf'))
    root_cells <- colnames(cds)[SummarizedExperiment::colData(cds)$trajectory_identity == root]
    closest <- as.matrix(cds@principal_graph_aux[['UMAP']]$pr_graph_cell_proj_closest_vertex)
    vertices <- igraph::V(monocle3::principal_graph(cds)[['UMAP']])$name
    root_index <- as.integer(names(which.max(table(closest[root_cells, 1]))))
    if (length(root_index) != 1L || is.na(root_index) || !root_index %in% seq_along(vertices)) stop('Root principal node could not be resolved.')
    root_node <- vertices[root_index]
    cds <- monocle3::order_cells(cds, root_pr_nodes = root_node)
    pt <- monocle3::pseudotime(cds)
    write_tsv(data.frame(Cell = names(pt), Pseudotime = as.numeric(pt)), file.path(out, 'pseudotime.tsv'))
    if (any(!is.finite(pt))) warning('Some cells are unreachable from the selected root; see pseudotime.tsv.')
    save_plot(monocle3::plot_cells(cds, color_cells_by = 'pseudotime', label_cell_groups = FALSE,
              label_leaves = FALSE, label_branch_points = FALSE), file.path(out, 'pseudotime.pdf'))
    a$monocle3_pseudotime <- unname(pt[colnames(a)])
    a$monocle3_pseudotime[!is.finite(a$monocle3_pseudotime)] <- NA_real_
    save_plot(FeaturePlot(a, features = 'monocle3_pseudotime'), file.path(out, 'monocle3_pseudotime.pdf'))
    saveRDS(a, file.path(out, 'seurat_pseudotime.rds'))
    saveRDS(cds, file.path(out, 'monocle3.rds'))
    test <- monocle3::graph_test(cds, neighbor_graph = 'principal_graph', cores = cores)
    write_tsv(test, file.path(out, 'graph_test.tsv'), TRUE)
    ids <- rownames(test)[!is.na(test$q_value) & test$q_value < 0.01]
    if (length(ids) < 2L) return(invisible(cds))
    modules <- monocle3::find_gene_modules(cds[ids, ], resolution = 1e-2)
    write_tsv(modules[, c('id', 'module')], file.path(out, 'gene_modules.tsv'))
    cell_groups <- data.frame(cell = colnames(cds), cell_group = SummarizedExperiment::colData(cds)$trajectory_identity)
    agg <- monocle3::aggregate_gene_expression(cds, modules, cell_groups)
    rownames(agg) <- paste('Module', rownames(agg))
    write_tsv(agg, file.path(out, 'module_expression.tsv'), TRUE)
    if (nrow(agg) > 1L && ncol(agg) > 0L && all(is.finite(agg)) && all(apply(agg, 2, sd) > 0)) {
        pheatmap::pheatmap(agg, cluster_cols = FALSE, scale = 'column', clustering_method = 'ward.D2',
                           filename = file.path(out, 'module_heatmap.pdf'))
    } else warning('Module heatmap skipped because column scaling or clustering is undefined.')
    invisible(cds)
}

# ---- Command-line interface ----
# Examples:
# Rscript single_cell_analysis_plotting.R harmony input.rds out --batch=orig.ident --dims=30
# Rscript single_cell_analysis_plotting.R umap input.rds out --group=celltype --split=Group
# Rscript single_cell_analysis_plotting.R feature input.rds out --genes=genes.txt
# Rscript single_cell_analysis_plotting.R density input.rds out --genes=genes.txt --limits=0.01,0.02
# Rscript single_cell_analysis_plotting.R dot input.rds out --genes=genes.txt --group=celltype
# Rscript single_cell_analysis_plotting.R markers input.rds out --group=celltype --min-pct=0.25 --logfc=0.25
# Rscript single_cell_analysis_plotting.R average input.rds out --genes=genes.txt
# Rscript single_cell_analysis_plotting.R composition input.rds out --group=organ1 --celltype=celltype
# Rscript single_cell_analysis_plotting.R sample-proportions B_cells.rds out --sample=orig.ident --group=Group --control=Naive --celltype=celltype
# Rscript single_cell_analysis_plotting.R monocle3 LPS_infected_B_cells.rds out --group=celltype --root=Naive_B
# Labels, gene lists and filenames in these examples must match the actual inputs.

main <- function() {
    args <- commandArgs(trailingOnly = TRUE)
    if (!length(args) || '--help' %in% args) {
        cat('Usage: Rscript single_cell_analysis_plotting.R MODE INPUT.rds OUTDIR [--key=value ...]\n',
            'Modes: cluster, harmony, umap, feature, density, dot, markers, average, composition, sample-proportions, monocle3\n',
            'Options: --group=celltype --genes=genes.txt --split=Group --batch=orig.ident\n',
            '         --dims=30 --resolution=0.5 --subset=cluster1,cluster2 --min-pct=0.20 --logfc=0.20\n',
            '         --limits=0.01,0.02 --celltype=celltype --sample=orig.ident --control=Naive\n',
            '         --targets=Naive_B,ACB2 --root=Naive_B --cores=5 --reduction=umap\n', sep = '')
        return(invisible(NULL))
    }
    if (length(args) < 3L) stop('MODE, INPUT.rds and OUTDIR are required.')
    mode <- args[1]; out <- args[3]
    modes <- c('cluster', 'harmony', 'umap', 'feature', 'density', 'dot', 'markers', 'average', 'composition', 'sample-proportions', 'monocle3')
    if (!mode %in% modes) stop('Unknown mode: ', mode)
    opts <- list()
    for (arg in args[-seq_len(3L)]) {
        if (!grepl('^--[^=]+=.+$', arg)) stop('Expected --key=value: ', arg)
        key <- sub('^--([^=]+)=.*$', '\\1', arg)
        if (key %in% names(opts)) stop('Duplicate option: ', key)
        opts[[key]] <- sub('^--[^=]+=', '', arg)
    }
    allowed <- c('group', 'genes', 'split', 'batch', 'dims', 'resolution', 'subset', 'min-pct', 'logfc', 'limits', 'celltype', 'sample', 'control', 'targets', 'root', 'cores', 'reduction')
    if (length(setdiff(names(opts), allowed))) stop('Unknown option: ', paste(setdiff(names(opts), allowed), collapse = ', '))
    opt <- function(key, default = NULL, required = FALSE) {
        val <- opts[[key]]
        if (is.null(val)) val <- default
        if (is.null(val) && required) stop('Required option: --', key, '=VALUE')
        val
    }
    num <- function(key, default, min = 0, integer = FALSE) {
        val <- suppressWarnings(as.numeric(opt(key, default)))
        if (length(val) != 1L || !is.finite(val) || val < min || (integer && val != floor(val))) stop('Invalid numeric option: ', key)
        val
    }
    csv <- function(key) { x <- opt(key); if (is.null(x)) NULL else trimws(strsplit(x, ',', fixed = TRUE)[[1]]) }
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    a <- readRDS(args[2])
    if (!inherits(a, 'Seurat')) stop('Input must be a Seurat object.')
    group <- opt('group', 'celltype')
    if (mode %in% c('cluster', 'harmony')) {
        batch <- if (mode == 'harmony') opt('batch', required = TRUE) else NULL
        cluster_cells(a, out, num('dims', 30, 1, TRUE), num('resolution', 0.5), batch, csv('subset'))
    } else if (mode == 'umap') {
        plot_umap(a, out, group, opt('split'), opt('reduction', 'umap'))
    } else if (mode %in% c('feature', 'density', 'dot')) {
        limits <- csv('limits')
        if (!is.null(limits)) {
            limits <- as.numeric(limits)
            if (length(limits) != 2L || any(!is.finite(limits)) || limits[1] >= limits[2]) stop('Invalid density limits.')
        }
        plot_features(a, read_genes(opt('genes', required = TRUE), a), out, mode, group, limits)
    } else if (mode == 'markers') {
        pct <- num('min-pct', 0.20)
        if (pct > 1) stop('--min-pct must be <= 1.')
        marker_heatmaps(a, out, group, pct, num('logfc', 0.20))
    } else if (mode == 'average') {
        average_heatmap(a, read_genes(opt('genes', required = TRUE), a), out, group)
    } else if (mode == 'composition') {
        plot_composition(a, out, opt('group', 'organ1'), opt('celltype', 'celltype'))
    } else if (mode == 'sample-proportions') {
        plot_sample_proportions(a, out, opt('sample', required = TRUE), opt('group', required = TRUE),
                                opt('celltype', 'celltype'), opt('control', required = TRUE), csv('targets'))
    } else if (mode == 'monocle3') {
        run_monocle3(a, out, group, opt('root', required = TRUE), num('cores', 5, 1, TRUE))
    }
    capture.output(sessionInfo(), file = file.path(out, 'sessionInfo.txt'))
}

if (sys.nframe() == 0L) main()
