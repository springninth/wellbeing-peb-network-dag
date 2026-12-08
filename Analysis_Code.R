# ==============================================================================
# Project: Reciprocal Links Between Well-Being and Pro-Environmental Behavior
# Methods: GGM, Community Detection, Split-Half Replication, Gender NCT,
#          Bootstrap Accuracy & Stability, and Bayesian Network DAG / CPDAG
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. Environment Setup and Package Loading
# ------------------------------------------------------------------------------
required_pkgs <- c(
  "qgraph", "bootnet", "mgm", "ggplot2", "networktools",
  "NetworkComparisonTest", "bnlearn", "tidyverse", "igraph",
  "psych", "gridExtra", "Hmisc"
)
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
  library(pkg, character.only = TRUE)
}
has_flextable <- requireNamespace("flextable", quietly = TRUE) &&
                 requireNamespace("officer", quietly = TRUE)
if (has_flextable) {
  library(flextable)
  library(officer)
}

# ------------------------------------------------------------------------------
# 2. Data Loading and Variable Construction
# ------------------------------------------------------------------------------
# Ensure "data_wellbeing_peb_clean.csv" is in the working directory.
# Note: All 19 PEBS items are aligned to Markle (2013) scoring (1-5, higher =
# greater pro-environmental engagement), including PEBS_Food1-3 (1 = No, 5 = Yes).
data_raw <- read.csv("data_wellbeing_peb_clean.csv", stringsAsFactors = FALSE)

data <- data.frame(
  CB  = rowMeans(data_raw[, grep("^PEBS_Conservation", colnames(data_raw))], na.rm = TRUE),
  EC  = rowMeans(data_raw[, grep("^PEBS_Environmental_citizenship", colnames(data_raw))], na.rm = TRUE),
  SFC = rowMeans(data_raw[, grep("^PEBS_Food", colnames(data_raw))], na.rm = TRUE),
  Tra = rowMeans(data_raw[, grep("^PEBS_Transportation", colnames(data_raw))], na.rm = TRUE),
  EWB = rowMeans(data_raw[, grep("^Mental_Health_Continuum_EWB", colnames(data_raw))], na.rm = TRUE),
  SWB = rowMeans(data_raw[, grep("^Mental_Health_Continuum_SWB", colnames(data_raw))], na.rm = TRUE),
  PWB = rowMeans(data_raw[, grep("^Mental_Health_Continuum_PWB", colnames(data_raw))], na.rm = TRUE)
)
data <- na.omit(data)
data <- as.data.frame(lapply(data, as.numeric))

# Verify correlation matrix is positive definite
stopifnot(all(eigen(cor(data), symmetric = TRUE, only.values = TRUE)$values > 0))

# Plotting constants (unified palette across Figures 1-4 and Fig. S4)
longnames <- c(
  "Conservation behavior", "Environmental citizenship",
  "Sustainable food consumption", "Sustainable transportation",
  "Emotional well-being", "Social well-being", "Psychological well-being"
)
comms    <- c(rep("Pro-environmental Behavior", 4), rep("Well-being", 3))
colors   <- c("#bdd7e7", "#c7e9c0") # Blue = PEB, Green = Well-being
col_list <- list("PEB" = 1:4, "WB" = 5:7)
node_pie_colors <- c(rep(colors[1], 4), rep(colors[2], 3))

# ==============================================================================
# Part 1: Main Figures (Figures 1-4)
# ==============================================================================

# ------------------------------------------------------------------------------
# 3. Figure 1: Full-Sample GGM, Community Detection, and Centrality
# ------------------------------------------------------------------------------

# Fig. 1a: Regularized GGM Network
set.seed(123)
NET <- estimateNetwork(data, default = "EBICglasso", lambda.min.ratio = 0.001)
fit_mgm <- mgm(as.matrix(data), type = rep("g", 7), level = rep(1, 7), lambdaSel = "EBIC")
pred <- predict(fit_mgm, data, errorCon = "R2")

cat("Non-zero edges:", sum(NET$graph[upper.tri(NET$graph)] != 0), "/ 21\n")
cat("Mean node predictability (R2):", round(mean(pred$error$R2), 3), "\n")

L <- qgraph(NET$graph, layout = "spring", groups = col_list, DoNotPlot = TRUE)$layout
edge_col_full <- matrix("black", 7, 7)
edge_col_full[NET$graph > 0] <- "blue"
edge_col_full[NET$graph < 0] <- "red"

qgraph(
  NET$graph, layout = L, groups = col_list, nodeNames = longnames,
  color = colors, pie = pred$error$R2, pieColor = node_pie_colors,
  edge.color = edge_col_full, negDashed = TRUE, borders = TRUE,
  legend = TRUE, legend.cex = 0.45, main = "Figure 1a: GGM Network"
)

# Fig. 1b: Exploratory Community Detection Heatmap (4 algorithms)
adj_abs <- abs(NET$graph)
g_abs <- graph_from_adjacency_matrix(adj_abs, mode = "undirected", weighted = TRUE, diag = FALSE)
set.seed(2024)
T_Community <- data.frame(
  "Walktrap"    = as.factor(membership(cluster_walktrap(g_abs))),
  "Fast Greedy" = as.factor(membership(cluster_fast_greedy(g_abs))),
  "Leiden"      = as.factor(membership(cluster_leiden(g_abs, objective_function = "modularity"))),
  "Louvain"     = as.factor(apply(
    replicate(100, membership(cluster_louvain(g_abs))), 1,
    function(x) names(which.max(table(x)))
  )),
  check.names = FALSE
)
community_long <- T_Community %>%
  rownames_to_column("Node") %>%
  pivot_longer(cols = -Node, names_to = "Algorithm", values_to = "Community")

p_1b <- ggplot(
  community_long,
  aes(x = factor(Algorithm, levels = c("Walktrap", "Fast Greedy", "Leiden", "Louvain")),
      y = factor(Node, levels = colnames(data)), fill = Community)
) +
  geom_tile(color = "white", linewidth = 1.2) +
  scale_fill_manual(values = c("1" = "#CAB2D6", "2" = "#A6CEE3")) +
  geom_text(aes(label = Community), color = "white", fontface = "bold", size = 5) +
  theme_minimal() +
  labs(title = "Community Detection Comparison", x = "Algorithm", y = "Node") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"))
print(p_1b)

# Fig. 1c: Standardized Centrality (BEI and EI)
bridge_centrality <- bridge(NET$graph, communities = comms, normalize = FALSE)
p_1c_bei <- plot(
  bridge_centrality,
  include = "Bridge Expected Influence (1-step)",
  order = "alphabetical", zscore = TRUE
) +
  scale_x_continuous(limits = c(-2.5, 2.5)) +
  theme_bw() +
  theme(axis.text = element_text(size = 11))

p_1c_ei <- centralityPlot(
  NET, theme_bw = TRUE, scale = "z-scores",
  include = "ExpectedInfluence", orderBy = "default"
) +
  scale_x_continuous(limits = c(-2.5, 2.5)) +
  theme(axis.text = element_text(size = 11))

gridExtra::grid.arrange(p_1c_bei, p_1c_ei, nrow = 1)

# Variance-bias check (Terluin et al., 2016): SD vs. 1-step BEI
node_sds <- sapply(data, sd)
bei_full <- as.numeric(bridge_centrality$`Bridge Expected Influence (1-step)`)
var_bias_test <- cor.test(node_sds, bei_full)
cat(sprintf(
  "Variance-bias check (SD vs. BEI): r = %.3f, p = %.3f\n",
  var_bias_test$estimate, var_bias_test$p.value
))

# ------------------------------------------------------------------------------
# 4. Figure 2: Gender-Stratified Split-Half Internal Replication
# ------------------------------------------------------------------------------
set.seed(20240904)
df_replication <- data[, 1:7]
gender_vec <- data_raw$Gender[as.numeric(rownames(data))]
idx_w <- which(gender_vec == 2) # Women (n = 2,066 -> 1,033 per half)
idx_m <- which(gender_vec == 1) # Men   (n = 864   -> 432 per half)
A_idx <- sort(c(sample(idx_w, length(idx_w) %/% 2), sample(idx_m, length(idx_m) %/% 2)))
B_idx <- setdiff(seq_len(nrow(df_replication)), A_idx)
df_A  <- df_replication[A_idx, ]
df_B  <- df_replication[B_idx, ]

NET_A  <- estimateNetwork(df_A, default = "EBICglasso", lambda.min.ratio = 0.001)
NET_B  <- estimateNetwork(df_B, default = "EBICglasso", lambda.min.ratio = 0.001)
fit_A  <- mgm(as.matrix(df_A), type = rep("g", 7), level = rep(1, 7), lambdaSel = "EBIC")
fit_B  <- mgm(as.matrix(df_B), type = rep("g", 7), level = rep(1, 7), lambdaSel = "EBIC")
pred_A <- predict(fit_A, df_A, errorCon = "R2")
pred_B <- predict(fit_B, df_B, errorCon = "R2")

# Split-half Network Comparison Test (1,000 permutations)
set.seed(123)
nct_split <- NCT(df_A, df_B, it = 1000, binary.data = FALSE, progressbar = FALSE)
cat(sprintf(
  "Split-half NCT: M = %.3f (p = %.3f), S = %.3f (p = %.3f)\n",
  nct_split$nwinv.real, nct_split$nwinv.pval,
  nct_split$glstrinv.real, nct_split$glstrinv.pval
))

# Fig. 2a: Split-half GGMs with shared layout
avg_layout_rep <- averageLayout(list(NET_A$graph, NET_B$graph))
edge_col_A <- ifelse(NET_A$graph > 0, "blue", ifelse(NET_A$graph < 0, "red", "black"))
edge_col_B <- ifelse(NET_B$graph > 0, "blue", ifelse(NET_B$graph < 0, "red", "black"))

par(mfrow = c(1, 2))
qgraph(
  NET_A$graph, layout = avg_layout_rep, groups = col_list, nodeNames = longnames,
  color = colors, pie = pred_A$error$R2, pieColor = node_pie_colors,
  negDashed = TRUE, borders = TRUE, legend = FALSE, threshold = 0, label.cex = 1.2,
  edge.color = edge_col_A, main = paste0("Replication Sample A (n = ", nrow(df_A), ")")
)
qgraph(
  NET_B$graph, layout = avg_layout_rep, groups = col_list, nodeNames = longnames,
  color = colors, pie = pred_B$error$R2, pieColor = node_pie_colors,
  negDashed = TRUE, borders = TRUE, legend = FALSE, threshold = 0, label.cex = 1.2,
  edge.color = edge_col_B, main = paste0("Replication Sample B (n = ", nrow(df_B), ")")
)
par(mfrow = c(1, 1))

# Fig. 2b: BEI Stability Comparison (raw and within-sample z-scored)
nodes_vec <- c("CB", "EC", "SFC", "Tra", "EWB", "SWB", "PWB")
bc_A <- bridge(NET_A$graph, communities = comms, normalize = FALSE)
bc_B <- bridge(NET_B$graph, communities = comms, normalize = FALSE)

plot_df_base <- tibble(
  Node      = factor(nodes_vec, levels = nodes_vec),
  BEI_A_raw = as.numeric(bc_A$`Bridge Expected Influence (1-step)`),
  BEI_B_raw = as.numeric(bc_B$`Bridge Expected Influence (1-step)`),
  BEI_A_z   = as.numeric(scale(BEI_A_raw)),
  BEI_B_z   = as.numeric(scale(BEI_B_raw))
)

plot_diffs <- plot_df_base %>% mutate(diff_abs = abs(BEI_A_raw - BEI_B_raw))
max_row    <- plot_diffs[which.max(plot_diffs$diff_abs), ]
max_node   <- as.character(max_row$Node)
max_A      <- round(max_row$BEI_A_raw, 3)
max_B      <- round(max_row$BEI_B_raw, 3)
max_delta  <- round(max_row$diff_abs, 3)

custom_colors <- c("Sample A" = "#F8766D", "Sample B" = "#00BFC4")
custom_shapes <- c("Sample A" = 16, "Sample B" = 17)
y_min_raw <- min(0, min(plot_df_base$BEI_A_raw, plot_df_base$BEI_B_raw) - 0.02)
y_max_raw <- max(plot_df_base$BEI_A_raw, plot_df_base$BEI_B_raw) + 0.05

p_raw <- plot_df_base %>%
  select(Node, BEI_A_raw, BEI_B_raw) %>%
  pivot_longer(cols = -Node, names_to = "Sample", values_to = "BEI") %>%
  mutate(Sample = ifelse(grepl("_A", Sample), "Sample A", "Sample B")) %>%
  ggplot(aes(x = Node, y = BEI, group = Sample, color = Sample)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey75", linewidth = 0.4) +
  geom_line(aes(linetype = Sample), linewidth = 1.1) +
  geom_point(aes(shape = Sample), size = 3.5) +
  geom_vline(xintercept = which(levels(plot_df_base$Node) == max_node),
             linetype = "dotted", color = "grey50") +
  annotate("text", x = max_node, y = y_max_raw - 0.015,
           label = sprintf("A=%.3f B=%.3f \u0394=%.3f", max_A, max_B, max_delta),
           color = "black", hjust = 0.85, size = 3.4, fontface = "bold") +
  scale_color_manual(values = custom_colors) +
  scale_shape_manual(values = custom_shapes) +
  scale_y_continuous(limits = c(y_min_raw, y_max_raw)) +
  labs(title = "Replication BEI comparison (raw)", x = NULL,
       y = "Bridge Expected Influence (1-step)") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1),
        legend.position = "top", panel.grid.minor = element_blank())

p_z <- plot_df_base %>%
  select(Node, BEI_A_z, BEI_B_z) %>%
  pivot_longer(cols = -Node, names_to = "Sample", values_to = "BEI_z") %>%
  mutate(Sample = ifelse(grepl("_A", Sample), "Sample A", "Sample B")) %>%
  ggplot(aes(x = Node, y = BEI_z, group = Sample, color = Sample)) +
  geom_line(aes(linetype = Sample), linewidth = 1.1) +
  geom_point(aes(shape = Sample), size = 3.5) +
  scale_color_manual(values = custom_colors) +
  scale_shape_manual(values = custom_shapes) +
  scale_y_continuous(limits = c(-2.5, 2.5)) +
  labs(title = "Replication BEI comparison (z-scored)", x = NULL,
       y = "Bridge Expected Influence (1-step, z-score)") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1),
        legend.position = "top", panel.grid.minor = element_blank())

gridExtra::grid.arrange(p_raw, p_z, nrow = 1)

# ------------------------------------------------------------------------------
# 5. Figure 3: Gender-Stratified Networks and Network Comparison Test (NCT)
# ------------------------------------------------------------------------------
df_m <- data[gender_vec == 1, 1:7] # Men   (n = 864)
df_f <- data[gender_vec == 2, 1:7] # Women (n = 2,066)
cat("Gender subsample sizes: Men =", nrow(df_m), ", Women =", nrow(df_f), "\n")

NET_m  <- estimateNetwork(df_m, default = "EBICglasso", lambda.min.ratio = 0.001)
NET_f  <- estimateNetwork(df_f, default = "EBICglasso", lambda.min.ratio = 0.001)
fit_m  <- mgm(as.matrix(df_m), type = rep("g", 7), level = rep(1, 7), lambdaSel = "EBIC")
fit_f  <- mgm(as.matrix(df_f), type = rep("g", 7), level = rep(1, 7), lambdaSel = "EBIC")
pred_m <- predict(fit_m, df_m, errorCon = "R2")
pred_f <- predict(fit_f, df_f, errorCon = "R2")

# Fig. 3a & 3b: Male and Female Subsample Networks
edge_col_m <- ifelse(NET_m$graph > 0, "blue", ifelse(NET_m$graph < 0, "red", "black"))
edge_col_f <- ifelse(NET_f$graph > 0, "blue", ifelse(NET_f$graph < 0, "red", "black"))

par(mfrow = c(1, 2))
qgraph(
  NET_m$graph, layout = "spring", groups = col_list, nodeNames = longnames,
  color = colors, pie = pred_m$error$R2, pieColor = node_pie_colors,
  edge.color = edge_col_m, negDashed = TRUE, borders = TRUE, legend = FALSE,
  main = paste0("Figure 3a: Male Subsample (n = ", nrow(df_m), ")")
)
qgraph(
  NET_f$graph, layout = "spring", groups = col_list, nodeNames = longnames,
  color = colors, pie = pred_f$error$R2, pieColor = node_pie_colors,
  edge.color = edge_col_f, negDashed = TRUE, borders = TRUE, legend = FALSE,
  main = paste0("Figure 3b: Female Subsample (n = ", nrow(df_f), ")")
)
par(mfrow = c(1, 1))

# Fig. 3c & 3d: Permutation-Based Gender NCT (1,000 iterations, Holm-adjusted)
set.seed(123)
nct_gender <- NCT(
  data1 = df_f,
  data2 = df_m,
  it = 1000,
  binary.data = FALSE,
  test.edges = TRUE,
  test.centrality = TRUE,
  centrality = c("expectedInfluence", "bridgeExpectedInfluence"),
  communities = comms,
  p.adjust.methods = "holm",
  progressbar = FALSE
)
summary(nct_gender)

plot(nct_gender, what = "strength", main = "Figure 3c: Global Strength Difference by Gender")
plot(nct_gender, what = "network",  main = "Figure 3d: Network Structure Difference by Gender")

# ------------------------------------------------------------------------------
# 6. Figure 4 & Fig. S4: Bayesian Network DAG and CPDAG Equivalence Class
# ------------------------------------------------------------------------------
node_bg_colors <- c(
  rep("#bdd7e7", 4), # Pro-environmental Behavior (blue)
  rep("#c7e9c0", 3)  # Well-being (green)
)
netdata <- data[, c("CB", "EC", "SFC", "Tra", "EWB", "SWB", "PWB")]

set.seed(2023)
bootnet_bn <- boot.strength(
  netdata,
  R = 5000,
  algorithm = "hc",
  algorithm.args = list(restart = 50, perturb = 100)
)
avgnet    <- averaged.network(bootnet_bn)
cpdag_net <- cpdag(avgnet) # Markov equivalence class (Figure S4)
thresh    <- avgnet$learning$args[[1]]

cat("CPDAG compelled (directed) arcs:", nrow(directed.arcs(cpdag_net)), "\n")
print(directed.arcs(cpdag_net))
cat("CPDAG reversible (undirected) arcs:", nrow(undirected.arcs(cpdag_net)) / 2, "\n")
print(undirected.arcs(cpdag_net))

astr2 <- bootnet_bn[bootnet_bn$strength > thresh & bootnet_bn$direction > 0.50, ]
astr2$strength <- astr2$direction

if (requireNamespace("bnviewer", quietly = TRUE)) {
  library(bnviewer)
  clusters <- list(
    list(label = "Pro-environmental Behavior", shape = "icon",
         icon = list(code = "f135", color = "#bdd7e7"), nodes = colnames(netdata)[1:4]),
    list(label = "Well-being", shape = "icon",
         icon = list(code = "f0e7", color = "#c7e9c0"), nodes = colnames(netdata)[5:7])
  )
  fig4a <- strength.viewer(
    avgnet, bootnet_bn, bayesianNetwork.width = "100%", bayesianNetwork.height = "600px",
    bayesianNetwork.layout = "layout_components", node.size = 6, node.shape = "ellipse",
    node.font = list(color = "black", face = "Arial"),
    node.colors = list(background = node_bg_colors, border = "black",
                       highlight = list(background = "#e91eba", border = "black")),
    edges.smooth = TRUE, edges.dashes = FALSE, clusters = clusters
  )
  fig4b <- strength.viewer(
    avgnet, astr2, bayesianNetwork.width = "100%", bayesianNetwork.height = "600px",
    bayesianNetwork.layout = "layout_components", node.size = 6, node.shape = "ellipse",
    node.font = list(color = "black", face = "Arial"),
    node.colors = list(background = node_bg_colors, border = "black",
                       highlight = list(background = "#e91eba", border = "black")),
    edges.smooth = TRUE, edges.dashes = FALSE, clusters = clusters
  )
  print(fig4a)
  print(fig4b)
} else {
  message("Optional package 'bnviewer' is not installed; DAG/CPDAG estimation and Table S4 completed via 'bnlearn'.")
}

# Base plot fallback for Figure S4 (CPDAG)
if (requireNamespace("Rgraphviz", quietly = TRUE)) {
  graphviz.plot(cpdag_net, main = "Fig. S4: Completed Partially Directed Acyclic Graph (CPDAG)")
}

# ==============================================================================
# Part 2: Supplementary Tables (Tables S1-S4)
# ==============================================================================

# ------------------------------------------------------------------------------
# Table S1: Descriptive Statistics
# ------------------------------------------------------------------------------
analysis_data <- data %>%
  mutate(Age = data_raw$Age[as.numeric(rownames(data))]) %>%
  select(Age, CB, EC, SFC, Tra, EWB, SWB, PWB)

get_msd_row <- function(var_name, label, group_name) {
  if (!var_name %in% names(analysis_data)) {
    stop(paste("Error: variable not found in data frame:", var_name))
  }
  vec <- analysis_data[[var_name]]
  data.frame(
    Category = group_name,
    Variable = label,
    M  = sprintf("%.2f", mean(vec, na.rm = TRUE)),
    SD = sprintf("%.2f", sd(vec, na.rm = TRUE)),
    stringsAsFactors = FALSE
  )
}

table1_df <- rbind(
  get_msd_row("Age", "Age (years)", "Demographics"),
  get_msd_row("CB",  "Conservation behavior (CB)",         "Pro-environmental behaviors"),
  get_msd_row("EC",  "Environmental citizenship (EC)",     "Pro-environmental behaviors"),
  get_msd_row("SFC", "Sustainable food consumption (SFC)", "Pro-environmental behaviors"),
  get_msd_row("Tra", "Sustainable transportation (Tra)",   "Pro-environmental behaviors"),
  get_msd_row("EWB", "Emotional well-being (EWB)",         "Well-being"),
  get_msd_row("SWB", "Social well-being (SWB)",            "Well-being"),
  get_msd_row("PWB", "Psychological well-being (PWB)",     "Well-being")
)
print(table1_df)

# ------------------------------------------------------------------------------
# Table S2: Zero-Order Correlations, Distributions, and MHC-SF Reliability
# ------------------------------------------------------------------------------
cor_nodes <- c("CB", "EC", "SFC", "Tra", "EWB", "SWB", "PWB")
cor_res   <- rcorr(as.matrix(data[, cor_nodes]))
cor_mat   <- cor_res$r
p_mat     <- cor_res$P

fmt_num <- function(x) {
  s <- sprintf("%.2f", x)
  ifelse(s == "-0.00", "0.00", s)
}

cor_formatted <- matrix("", nrow = 7, ncol = 7)
for (i in 1:7) {
  for (j in 1:7) {
    if (j < i) {
      stars <- ifelse(p_mat[i, j] < 0.001, "***",
               ifelse(p_mat[i, j] < 0.01, "**",
               ifelse(p_mat[i, j] < 0.05, "*", "")))
      cor_formatted[i, j] <- paste0(fmt_num(cor_mat[i, j]), stars)
    } else if (i == j) {
      cor_formatted[i, j] <- "-"
    }
  }
}

# Full-scale PEBS reliability (19 mixed-format ordinal items: Pearson omega_t and
# polychoric ordinal alpha/omega) and reflective MHC-SF reliability
pebs_all <- data_raw[as.numeric(rownames(data)), grep("^PEBS_", colnames(data_raw))]
pebs_poly <- suppressWarnings(psych::polychoric(pebs_all)$rho)
cat("PEBS 19-item total McDonald's omega (4-factor):",
    sprintf("%.2f", suppressWarnings(psych::omega(pebs_all, nfactors = 4, plot = FALSE)$omega.tot)), "\n")
cat("PEBS 19-item ordinal alpha (polychoric):",
    sprintf("%.2f", suppressWarnings(psych::alpha(pebs_poly, check.keys = FALSE)$total$raw_alpha)), "\n")
cat("PEBS 19-item ordinal omega (polychoric, 4-factor):",
    sprintf("%.2f", suppressWarnings(psych::omega(pebs_poly, nfactors = 4, plot = FALSE)$omega.tot)), "\n")

mhc_dims <- c("Mental_Health_Continuum_EWB", "Mental_Health_Continuum_SWB", "Mental_Health_Continuum_PWB")
mhc_alphas <- sapply(mhc_dims, function(dim) {
  items <- data_raw[as.numeric(rownames(data)), grep(paste0("^", dim), colnames(data_raw)), drop = FALSE]
  sprintf("%.2f", psych::alpha(na.omit(items))$total$raw_alpha)
})
mhc_all <- data_raw[as.numeric(rownames(data)), grep("^Mental_Health_Continuum_", colnames(data_raw)), drop = FALSE]
cat("MHC-SF total Cronbach's alpha:", sprintf("%.2f", psych::alpha(mhc_all)$total$raw_alpha), "\n")
cat("MHC-SF subscale alphas (EWB/SWB/PWB):", paste(mhc_alphas, collapse = ", "), "\n")

s2_stats <- psych::describe(data[, cor_nodes])
means  <- fmt_num(s2_stats$mean)
sds    <- fmt_num(s2_stats$sd)
skews  <- fmt_num(s2_stats$skew)
kurts  <- fmt_num(s2_stats$kurtosis)
ranges <- c("1-5", "1-4.67", "1-5", "1-5", "0-5", "0-5", "0-5")

table_s2_df <- data.frame(
  "Study variables" = c("1. CB", "2. EC", "3. SFC", "4. Tra", "5. EWB", "6. SWB", "7. PWB"),
  as.data.frame(cor_formatted),
  check.names = FALSE
)
colnames(table_s2_df)[2:8] <- 1:7
extra_rows <- data.frame(
  "Study variables" = c("Mean", "SD", "Range", "Skewness", "Kurtosis"),
  matrix(rbind(means, sds, ranges, skews, kurts), nrow = 5),
  check.names = FALSE
)
colnames(extra_rows) <- colnames(table_s2_df)
table_s2_final <- rbind(table_s2_df, extra_rows)
print(table_s2_final)

# ------------------------------------------------------------------------------
# Table S3: Raw Centrality, Bridge Centrality, and Predictability
# ------------------------------------------------------------------------------
table_s3_final <- data.frame(
  Node         = cor_nodes,
  EI_Full      = round(as.numeric(rowSums(NET$graph)), 3),
  BEI_Full     = round(as.numeric(bridge(NET$graph, communities = comms, normalize = FALSE)$`Bridge Expected Influence (1-step)`), 3),
  Pred_Full    = round(as.numeric(pred$error$R2), 3),
  EI_SampleA   = round(as.numeric(rowSums(NET_A$graph)), 3),
  BEI_SampleA  = round(as.numeric(bc_A$`Bridge Expected Influence (1-step)`), 3),
  Pred_SampleA = round(as.numeric(pred_A$error$R2), 3),
  EI_SampleB   = round(as.numeric(rowSums(NET_B$graph)), 3),
  BEI_SampleB  = round(as.numeric(bc_B$`Bridge Expected Influence (1-step)`), 3),
  Pred_SampleB = round(as.numeric(pred_B$error$R2), 3)
)
print(table_s3_final)

# ------------------------------------------------------------------------------
# Table S4: DAG Path Importance (Delta BIC) and Directional Probabilities
# ------------------------------------------------------------------------------
bic_values <- arc.strength(avgnet, data = netdata, criterion = "bic-g")
dir_probs  <- bootnet_bn[, c("from", "to", "direction")]

table_s4_final <- data.frame(arcs(avgnet)) %>%
  left_join(bic_values, by = c("from", "to")) %>%
  left_join(dir_probs,  by = c("from", "to")) %>%
  select(From = from, To = to, Delta_BIC = strength, Directional_Probability = direction) %>%
  arrange(Delta_BIC)
print(table_s4_final)

# ==============================================================================
# Part 3: Supplementary Figures (Figs. S1-S3 and S5)
# ==============================================================================
# Use nCores = 1 with fixed seed so bootstrap draws are bit-for-bit reproducible
# across operating systems (parallel PSOCK workers do not inherit set.seed()).
n_cores <- 1

# Fig. S1: Bootstrapped 95% CIs of Edge Weights (1,000 nonparametric bootstraps)
set.seed(123)
boot_nonparam <- bootnet(
  NET, nBoots = 1000, type = "nonparametric",
  statistics = c("edge", "expectedInfluence"), nCores = n_cores
)
plot(boot_nonparam, labels = TRUE, order = "sample", plot = "area") +
  facet_wrap(~ type, labeller = as_labeller(c(edge = "Edge weight"))) +
  theme_bw(base_size = 11) +
  theme(legend.position = "top", legend.title = element_blank(),
        strip.text = element_text(size = 11.5, face = "bold", color = "black"))

# Fig. S2: Bootstrapped Difference Tests (alpha = 0.05) for Expected Influence
plot(boot_nonparam, statistics = "expectedInfluence", plot = "difference", order = "sample") +
  facet_wrap(~ type, labeller = as_labeller(c(expectedInfluence = "Expected influence"))) +
  theme(strip.text = element_text(size = 12, face = "bold", color = "black"),
        axis.text = element_text(size = 11, color = "black"))

# Fig. S5: Bootstrapped Difference Tests (alpha = 0.05) for Non-Zero Edge Weights
plot(boot_nonparam, statistics = "edge", plot = "difference", onlyNonZero = TRUE, order = "sample") +
  facet_wrap(~ type, labeller = as_labeller(c(edge = "Edge weight"))) +
  theme(strip.text = element_text(size = 13, face = "bold", color = "black"),
        axis.text.y = element_text(size = 11.5, color = "black"),
        axis.text.x = element_text(size = 11.0, color = "black", angle = 90, hjust = 1, vjust = 0.5))

# Fig. S3: Case-Dropping Subset Bootstrap Stability (EI and BEI)
set.seed(123)
boot_stability <- bootnet(
  NET, nBoots = 1000, type = "case",
  statistics = c("expectedInfluence", "bridgeExpectedInfluence"),
  communities = comms, nCores = n_cores
)
print(corStability(boot_stability))
nice_labs <- c(
  bridgeExpectedInfluence = "Bridge expected influence",
  expectedInfluence       = "Expected influence"
)
plot(boot_stability, statistics = c("expectedInfluence", "bridgeExpectedInfluence")) +
  scale_color_discrete(labels = nice_labs) +
  scale_fill_discrete(labels = nice_labs) +
  theme_bw(base_size = 12) +
  theme(legend.position = "top", legend.title = element_blank(),
        legend.text = element_text(size = 11.5, color = "black"))
