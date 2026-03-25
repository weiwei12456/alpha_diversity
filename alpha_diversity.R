#!/usr/bin/env Rscript

# Alpha Diversity Calculator for Galaxy
# Calculates multiple alpha diversity indices with statistical testing and visualization.

suppressPackageStartupMessages({
    library(optparse)
    library(phyloseq)
    library(vegan)
    library(ggplot2)
    library(ggpubr)
    library(dplyr)
})

# ---------------------------------------------------------------------------
# Command-line arguments
# ---------------------------------------------------------------------------
option_list <- list(
    # Input options
    make_option("--input_type", type = "character", default = "phyloseq",
                help = "Input type: 'phyloseq' or 'tabular'"),
    make_option("--phyloseq_rds", type = "character", default = NULL,
                help = "Path to phyloseq RDS file"),
    make_option("--otu_table", type = "character", default = NULL,
                help = "Path to tabular OTU table (samples as columns, taxa as rows)"),
    make_option("--metadata", type = "character", default = NULL,
                help = "Path to tabular sample metadata file"),
    make_option("--tree_file", type = "character", default = NULL,
                help = "Optional Newick tree file for Faith PD"),
    make_option("--taxa_are_rows", type = "logical", default = TRUE,
                help = "Are taxa rows in OTU table? [default: TRUE]"),

    # Analysis options
    make_option("--indices", type = "character", default = "Shannon,Simpson,Observed",
                help = "Comma-separated diversity indices to compute"),
    make_option("--grouping_variable", type = "character", default = NULL,
                help = "Column name in metadata for grouping"),
    make_option("--stat_test", type = "character", default = "kruskal",
                help = "Statistical test: kruskal, wilcoxon, anova, tukey"),

    # Plot options
    make_option("--color_scheme", type = "character", default = "Set2",
                help = "RColorBrewer palette name [default: Set2]"),
    make_option("--point_overlay", type = "logical", default = TRUE,
                help = "Overlay individual data points on box plots"),
    make_option("--jitter_width", type = "double", default = 0.2,
                help = "Jitter width for point overlay [default: 0.2]"),
    make_option("--show_signif", type = "logical", default = TRUE,
                help = "Show significance brackets on plots"),
    make_option("--plot_width", type = "double", default = 10,
                help = "Plot width in inches [default: 10]"),
    make_option("--plot_height", type = "double", default = 7,
                help = "Plot height in inches [default: 7]"),

    # Output files
    make_option("--output_diversity", type = "character", default = "diversity_table.tsv",
                help = "Output diversity table TSV"),
    make_option("--output_stats", type = "character", default = "stats_results.tsv",
                help = "Output statistical test results TSV"),
    make_option("--output_plot", type = "character", default = "boxplot.pdf",
                help = "Output box plot PDF")
)

opt <- parse_args(OptionParser(option_list = option_list))

# ---------------------------------------------------------------------------
# Helper: safe stop with informative message
# ---------------------------------------------------------------------------
stop_with_msg <- function(msg) {
    message(paste0("[ERROR] ", msg))
    quit(status = 1, save = "no")
}

# ---------------------------------------------------------------------------
# Validate essential arguments
# ---------------------------------------------------------------------------
if (is.null(opt$grouping_variable) || opt$grouping_variable == "") {
    stop_with_msg("A grouping variable (--grouping_variable) must be specified.")
}

selected_indices <- trimws(unlist(strsplit(opt$indices, ",")))
valid_indices <- c("Shannon", "Simpson", "InvSimpson", "Chao1", "ACE",
                    "Observed", "Fisher", "Pielou", "PD")
invalid <- setdiff(selected_indices, valid_indices)
if (length(invalid) > 0) {
    stop_with_msg(paste("Invalid diversity index:", paste(invalid, collapse = ", "),
                        "\nValid options:", paste(valid_indices, collapse = ", ")))
}
if (length(selected_indices) == 0) {
    stop_with_msg("At least one diversity index must be selected.")
}

# ---------------------------------------------------------------------------
# Load / build phyloseq object
# ---------------------------------------------------------------------------
message("[INFO] Loading input data ...")

if (opt$input_type == "phyloseq") {
    if (is.null(opt$phyloseq_rds)) {
        stop_with_msg("--phyloseq_rds is required when input_type is 'phyloseq'.")
    }
    if (!file.exists(opt$phyloseq_rds)) {
        stop_with_msg(paste("Phyloseq RDS file not found:", opt$phyloseq_rds))
    }
    physeq <- tryCatch(readRDS(opt$phyloseq_rds), error = function(e) {
        stop_with_msg(paste("Failed to read phyloseq RDS:", e$message))
    })
    if (!inherits(physeq, "phyloseq")) {
        stop_with_msg("The RDS file does not contain a phyloseq object.")
    }
} else if (opt$input_type == "tabular") {
    if (is.null(opt$otu_table) || is.null(opt$metadata)) {
        stop_with_msg("Both --otu_table and --metadata are required for tabular input.")
    }
    if (!file.exists(opt$otu_table)) stop_with_msg(paste("OTU table not found:", opt$otu_table))
    if (!file.exists(opt$metadata))  stop_with_msg(paste("Metadata file not found:", opt$metadata))

    otu_raw <- tryCatch(
        read.table(opt$otu_table, header = TRUE, sep = "\t", row.names = 1,
                    check.names = FALSE, comment.char = ""),
        error = function(e) stop_with_msg(paste("Failed to read OTU table:", e$message))
    )
    meta_raw <- tryCatch(
        read.table(opt$metadata, header = TRUE, sep = "\t", row.names = 1,
                    check.names = FALSE, comment.char = ""),
        error = function(e) stop_with_msg(paste("Failed to read metadata:", e$message))
    )

    otu_mat <- as.matrix(otu_raw)
    if (!is.numeric(otu_mat)) {
        stop_with_msg("OTU table must contain only numeric count data.")
    }

    OTU <- otu_table(otu_mat, taxa_are_rows = opt$taxa_are_rows)
    META <- sample_data(meta_raw)

    # Intersect samples present in both
    common_samples <- intersect(sample_names(OTU), sample_names(META))
    if (length(common_samples) == 0) {
        stop_with_msg("No common sample names found between OTU table and metadata.")
    }
    physeq <- phyloseq(OTU, META)

    # Optionally attach tree
    if (!is.null(opt$tree_file) && file.exists(opt$tree_file)) {
        tree <- tryCatch(ape::read.tree(opt$tree_file), error = function(e) {
            message(paste("[WARN] Could not read tree file:", e$message))
            NULL
        })
        if (!is.null(tree)) {
            physeq <- merge_phyloseq(physeq, tree)
        }
    }
} else {
    stop_with_msg("Invalid --input_type. Must be 'phyloseq' or 'tabular'.")
}

# ---------------------------------------------------------------------------
# Validate grouping variable
# ---------------------------------------------------------------------------
samp_data <- as(sample_data(physeq), "data.frame")
grp_var <- opt$grouping_variable

if (!grp_var %in% colnames(samp_data)) {
    stop_with_msg(paste0("Grouping variable '", grp_var, "' not found in sample metadata.\n",
                         "Available columns: ", paste(colnames(samp_data), collapse = ", ")))
}

groups <- samp_data[[grp_var]]
if (all(is.na(groups))) {
    stop_with_msg(paste0("All values are NA for grouping variable '", grp_var, "'."))
}
n_groups <- length(unique(na.omit(groups)))
message(paste("[INFO] Grouping variable:", grp_var, "with", n_groups, "groups"))

# ---------------------------------------------------------------------------
# Calculate alpha diversity indices
# ---------------------------------------------------------------------------
message("[INFO] Calculating alpha diversity indices ...")

otu_mat <- as(otu_table(physeq), "matrix")
# vegan expects samples as rows
if (taxa_are_rows(physeq)) {
    otu_mat_t <- t(otu_mat)
} else {
    otu_mat_t <- otu_mat
}

# Ensure integer counts for indices that require them
otu_int <- round(otu_mat_t)

results <- data.frame(SampleID = sample_names(physeq), stringsAsFactors = FALSE)

calc_index <- function(index_name) {
    tryCatch({
        switch(index_name,
            "Shannon" = {
                vegan::diversity(otu_int, index = "shannon")
            },
            "Simpson" = {
                vegan::diversity(otu_int, index = "simpson")
            },
            "InvSimpson" = {
                vegan::diversity(otu_int, index = "invsimpson")
            },
            "Chao1" = {
                t(apply(otu_int, 1, function(x) {
                    fossil_chao <- tryCatch(
                        estimateR(x)["S.chao1"],
                        error = function(e) NA
                    )
                    fossil_chao
                }))
            },
            "ACE" = {
                t(apply(otu_int, 1, function(x) {
                    ace_val <- tryCatch(
                        estimateR(x)["S.ACE"],
                        error = function(e) NA
                    )
                    ace_val
                }))
            },
            "Observed" = {
                apply(otu_int, 1, function(x) sum(x > 0))
            },
            "Fisher" = {
                vegan::fisher.alpha(otu_int)
            },
            "Pielou" = {
                H <- vegan::diversity(otu_int, index = "shannon")
                S <- apply(otu_int, 1, function(x) sum(x > 0))
                ifelse(S > 1, H / log(S), NA)
            },
            "PD" = {
                if (is.null(phy_tree(physeq, errorIfNULL = FALSE))) {
                    message("[WARN] No phylogenetic tree available. Skipping PD.")
                    rep(NA, nsamples(physeq))
                } else {
                    # picante for Faith PD
                    if (!requireNamespace("picante", quietly = TRUE)) {
                        message("[WARN] picante package not available. Skipping PD.")
                        rep(NA, nsamples(physeq))
                    } else {
                        tree <- phy_tree(physeq)
                        pd_result <- picante::pd(otu_int, tree, include.root = TRUE)
                        pd_result$PD
                    }
                }
            }
        )
    }, error = function(e) {
        message(paste("[WARN] Error computing", index_name, ":", e$message))
        rep(NA, nrow(otu_int))
    })
}

for (idx in selected_indices) {
    message(paste("  Computing:", idx))
    vals <- calc_index(idx)
    if (is.matrix(vals) || is.array(vals)) {
        vals <- as.numeric(vals)
    }
    results[[idx]] <- vals
}

# Attach group info
results[[grp_var]] <- samp_data[results$SampleID, grp_var]

# ---------------------------------------------------------------------------
# Write diversity table
# ---------------------------------------------------------------------------
message("[INFO] Writing diversity table ...")
write.table(results, file = opt$output_diversity, sep = "\t",
            row.names = FALSE, quote = FALSE)

# ---------------------------------------------------------------------------
# Statistical testing
# ---------------------------------------------------------------------------
message("[INFO] Performing statistical tests ...")

stat_results_list <- list()

for (idx in selected_indices) {
    vals <- results[[idx]]
    grps <- factor(results[[grp_var]])

    # Remove NAs
    keep <- !is.na(vals) & !is.na(grps)
    vals_clean <- vals[keep]
    grps_clean <- grps[keep]

    if (length(unique(grps_clean)) < 2) {
        stat_results_list[[length(stat_results_list) + 1]] <- data.frame(
            Index = idx, Test = opt$stat_test, Comparison = "ALL",
            Statistic = NA, P_value = NA, P_adjusted = NA, Significance = "NS",
            Note = "Fewer than 2 groups with data",
            stringsAsFactors = FALSE
        )
        next
    }

    if (opt$stat_test == "kruskal") {
        kt <- tryCatch(kruskal.test(vals_clean ~ grps_clean), error = function(e) NULL)
        if (!is.null(kt)) {
            stat_results_list[[length(stat_results_list) + 1]] <- data.frame(
                Index = idx, Test = "Kruskal-Wallis",
                Comparison = "Overall",
                Statistic = round(kt$statistic, 4),
                P_value = signif(kt$p.value, 4),
                P_adjusted = NA,
                Significance = ifelse(kt$p.value < 0.001, "***",
                               ifelse(kt$p.value < 0.01, "**",
                               ifelse(kt$p.value < 0.05, "*", "NS"))),
                Note = paste("df =", kt$parameter),
                stringsAsFactors = FALSE
            )
        }
    } else if (opt$stat_test == "wilcoxon") {
        group_levels <- levels(grps_clean)
        pairs <- combn(group_levels, 2, simplify = FALSE)
        p_values <- c()
        pair_labels <- c()
        statistics <- c()

        for (pair in pairs) {
            g1 <- vals_clean[grps_clean == pair[1]]
            g2 <- vals_clean[grps_clean == pair[2]]
            wt <- tryCatch(
                wilcox.test(g1, g2, exact = FALSE),
                error = function(e) NULL
            )
            if (!is.null(wt)) {
                p_values <- c(p_values, wt$p.value)
                pair_labels <- c(pair_labels, paste(pair[1], "vs", pair[2]))
                statistics <- c(statistics, wt$statistic)
            }
        }

        if (length(p_values) > 0) {
            p_adj <- p.adjust(p_values, method = "BH")
            for (i in seq_along(p_values)) {
                stat_results_list[[length(stat_results_list) + 1]] <- data.frame(
                    Index = idx, Test = "Wilcoxon",
                    Comparison = pair_labels[i],
                    Statistic = round(statistics[i], 4),
                    P_value = signif(p_values[i], 4),
                    P_adjusted = signif(p_adj[i], 4),
                    Significance = ifelse(p_adj[i] < 0.001, "***",
                                   ifelse(p_adj[i] < 0.01, "**",
                                   ifelse(p_adj[i] < 0.05, "*", "NS"))),
                    Note = "BH-adjusted",
                    stringsAsFactors = FALSE
                )
            }
        }
    } else if (opt$stat_test == "anova") {
        df_aov <- data.frame(value = vals_clean, group = grps_clean)
        aov_res <- tryCatch(aov(value ~ group, data = df_aov), error = function(e) NULL)
        if (!is.null(aov_res)) {
            aov_summ <- summary(aov_res)
            f_val <- aov_summ[[1]][["F value"]][1]
            p_val <- aov_summ[[1]][["Pr(>F)"]][1]
            stat_results_list[[length(stat_results_list) + 1]] <- data.frame(
                Index = idx, Test = "ANOVA",
                Comparison = "Overall",
                Statistic = round(f_val, 4),
                P_value = signif(p_val, 4),
                P_adjusted = NA,
                Significance = ifelse(p_val < 0.001, "***",
                               ifelse(p_val < 0.01, "**",
                               ifelse(p_val < 0.05, "*", "NS"))),
                Note = paste("df =", aov_summ[[1]][["Df"]][1], ",",
                             aov_summ[[1]][["Df"]][2]),
                stringsAsFactors = FALSE
            )
        }
    } else if (opt$stat_test == "tukey") {
        df_aov <- data.frame(value = vals_clean, group = grps_clean)
        aov_res <- tryCatch(aov(value ~ group, data = df_aov), error = function(e) NULL)
        if (!is.null(aov_res)) {
            tukey_res <- tryCatch(TukeyHSD(aov_res), error = function(e) NULL)
            if (!is.null(tukey_res)) {
                tukey_df <- as.data.frame(tukey_res$group)
                tukey_df$Comparison <- rownames(tukey_df)
                for (i in seq_len(nrow(tukey_df))) {
                    stat_results_list[[length(stat_results_list) + 1]] <- data.frame(
                        Index = idx, Test = "Tukey HSD",
                        Comparison = tukey_df$Comparison[i],
                        Statistic = round(tukey_df$diff[i], 4),
                        P_value = signif(tukey_df$`p adj`[i], 4),
                        P_adjusted = signif(tukey_df$`p adj`[i], 4),
                        Significance = ifelse(tukey_df$`p adj`[i] < 0.001, "***",
                                       ifelse(tukey_df$`p adj`[i] < 0.01, "**",
                                       ifelse(tukey_df$`p adj`[i] < 0.05, "*", "NS"))),
                        Note = paste0("CI [", round(tukey_df$lwr[i], 4), ", ",
                                      round(tukey_df$upr[i], 4), "]"),
                        stringsAsFactors = FALSE
                    )
                }
            }
        }
    } else {
        stop_with_msg(paste("Unknown statistical test:", opt$stat_test))
    }
}

if (length(stat_results_list) > 0) {
    stat_results <- do.call(rbind, stat_results_list)
} else {
    stat_results <- data.frame(
        Index = character(), Test = character(), Comparison = character(),
        Statistic = numeric(), P_value = numeric(), P_adjusted = numeric(),
        Significance = character(), Note = character(),
        stringsAsFactors = FALSE
    )
}

write.table(stat_results, file = opt$output_stats, sep = "\t",
            row.names = FALSE, quote = FALSE)

# ---------------------------------------------------------------------------
# Visualization: box plots
# ---------------------------------------------------------------------------
message("[INFO] Generating box plots ...")

# Reshape to long format for faceted plotting
plot_indices <- intersect(selected_indices, colnames(results))
if (length(plot_indices) == 0) {
    stop_with_msg("No valid indices to plot.")
}

long_df <- tidyr::pivot_longer(
    results,
    cols = all_of(plot_indices),
    names_to = "Index",
    values_to = "Value"
)
long_df$Index <- factor(long_df$Index, levels = plot_indices)
long_df$Group <- long_df[[grp_var]]

# Build the base plot
p <- ggplot(long_df, aes(x = Group, y = Value, fill = Group)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7) +
    facet_wrap(~ Index, scales = "free_y", ncol = min(length(plot_indices), 3)) +
    scale_fill_brewer(palette = opt$color_scheme) +
    theme_bw(base_size = 12) +
    theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom",
        strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(face = "bold")
    ) +
    labs(x = grp_var, y = "Diversity Value", fill = grp_var,
         title = "Alpha Diversity Indices")

# Point overlay
if (opt$point_overlay) {
    p <- p + geom_jitter(width = opt$jitter_width, size = 1.5, alpha = 0.6)
}

# Significance brackets
if (opt$show_signif && n_groups >= 2) {
    # Determine comparisons and method for stat_compare_means
    if (opt$stat_test %in% c("wilcoxon", "tukey")) {
        group_levels <- unique(na.omit(long_df$Group))
        comparisons <- combn(as.character(group_levels), 2, simplify = FALSE)
        if (length(comparisons) <= 10) {
            method_label <- ifelse(opt$stat_test == "wilcoxon", "wilcox.test", "t.test")
            p <- p + stat_compare_means(
                comparisons = comparisons,
                method = method_label,
                label = "p.signif",
                hide.ns = TRUE,
                size = 3.5
            )
        }
    } else {
        method_label <- ifelse(opt$stat_test == "anova", "anova", "kruskal.test")
        p <- p + stat_compare_means(method = method_label, label.y.npc = "top",
                                     size = 3.5)
    }
}

# Save plot
pdf(opt$output_plot, width = opt$plot_width, height = opt$plot_height)
print(p)
invisible(dev.off())

message("[INFO] Alpha diversity analysis complete.")
message(paste("[INFO] Diversity table:", opt$output_diversity))
message(paste("[INFO] Statistical results:", opt$output_stats))
message(paste("[INFO] Box plot:", opt$output_plot))
