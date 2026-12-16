#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(ComplexHeatmap)
    library(circlize)
    library(grid)
    library(pheatmap)
    library(ggVennDiagram)
    library(ggplot2)
    library(stringr)
    library(VennDiagram)
    library(optparse)
})

option_list <- list(
  make_option(c("-i", "--input"), type="character", default=NULL, help="Input file path (File containing dN-dS values of all core genes)"),
  make_option(c("-o", "--output"), type="character", default=NULL, help="Output directory path")
)
opt <- parse_args(OptionParser(option_list=option_list))

df <- read.csv(opt$input)
mat <- as.matrix(df[, 3:(ncol(df)-2)])
rownames(mat) <- df$Gene
mat <- mat[complete.cases(mat), ]

# HEATMAP (with continuous colour scale)

min_val <- min(mat, na.rm = TRUE)
if(min_val >= 0) min_val <- -1e-5

max_val <- max(mat, na.rm = TRUE)
if(max_val <= 0) max_val <- 1e-5 

hc_rows <- hclust(dist(mat))
mat_plot <- mat
colnames(mat_plot) <- gsub("_", " ", colnames(mat_plot))
max_abs <- max(abs(min_val), abs(max_val))

if (abs(min_val) > abs(max_val)) {
  mat_plot[mat_plot > 0] <- (mat_plot[mat_plot > 0] / max_val) * max_abs
} else {
  mat_plot[mat_plot < 0] <- (mat_plot[mat_plot < 0] / abs(min_val)) * max_abs
}

my_breaks <- seq(-max_abs, max_abs, length.out = 101)

my_colors <- c(
  colorRampPalette(c("darkorange", "white"))(50), 
  colorRampPalette(c("#6666FF", "darkblue"))(50)
)

base_ticks <- seq(round(min_val, 1), 0, by = 0.2)
if (base_ticks[length(base_ticks)] != 0) {
  base_ticks <- c(base_ticks, 0)
}

leg_breaks <- c(base_ticks, max_abs)
leg_labels <- c(as.character(base_ticks), as.character(round(max_val, 3)))

unique_idx <- !duplicated(leg_breaks)
leg_breaks <- leg_breaks[unique_idx]
leg_labels <- leg_labels[unique_idx]

top_idx <- length(leg_labels)
leg_labels[top_idx] <- paste0("dN - dS\n\n", leg_labels[top_idx])

heatmap_cont <- pheatmap(mat_plot,
                        color = my_colors,
                        breaks = my_breaks,
                        cluster_rows = hc_rows,
                        cluster_cols = FALSE,
                        show_rownames = FALSE,
                        angle_col = "45",
                        fontsize = 20,               
                        fontsize_col = 25,           
                        # treeheight_row = 150,
                        legend_breaks = leg_breaks,
                        legend_labels = leg_labels
                )

heatmap_cont_filename_pdf=file.path(opt$output, "Heatmap_continuous_scale.pdf")
pdf(file=heatmap_cont_filename_pdf, width=20, height=30)
print(heatmap_cont)
invisible(dev.off())

heatmap_cont_filename_svg=file.path(opt$output, "Heatmap_continuous_scale.svg")
svg(file=heatmap_cont_filename_svg, width=20, height=30)
print(heatmap_cont)
invisible(dev.off())

# HEATMAP (with discrete colour scale)

mat_discrete <- sign(mat)
colnames(mat_discrete) <- gsub("_", " ", colnames(mat_discrete))

my_colors <- c("darkorange", "white", "blue")
my_breaks <- c(-1.5, -0.5, 0.5, 1.5)

leg_breaks <- c(-1, 0, 1)
leg_labels <- c("< 0", "0", "dN - dS\n> 0")

heatmap_disc <- pheatmap(mat_discrete,
         color = my_colors,
         breaks = my_breaks,
         cluster_rows = TRUE,      
         cluster_cols = FALSE,      
         show_rownames = FALSE,
         angle_col = "45",
         fontsize = 20,
         fontsize_col = 25,
         legend_breaks = leg_breaks,
         legend_labels = leg_labels,
         border_color = "grey80"    
)

heatmap_disc_filename_pdf=file.path(opt$output, "Heatmap_discrete_scale.pdf")
pdf(file=heatmap_disc_filename_pdf, width=20, height=30)
print(heatmap_disc)
invisible(dev.off())

heatmap_disc_filename_svg=file.path(opt$output, "Heatmap_discrete_scale.svg")
svg(file=heatmap_disc_filename_svg, width=20, height=30)
print(heatmap_disc)
invisible(dev.off())

# VENN DIAGRAMS

# dN - dS > 0

genes_gt_zero <- lapply(1:ncol(mat_discrete), function(i) {
  rownames(mat_discrete)[mat_discrete[, i] > 0]
})

names(genes_gt_zero) <- colnames(mat_discrete)

pos_select <- venn.diagram(
        x = genes_gt_zero,
        category.names = names(genes_gt_zero),
        filename = NULL,
        output = TRUE,
        
        # Circles
        lwd = 2,
        lty = 'blank',
        fill = c("firebrick4", "darkorange3", "springgreen4"),
        alpha = 0.4,
        
        # Numbers
        cex = 4,
        fontface = "bold",
        fontfamily = "sans",
        
        # Set names
        cat.cex = 4,
        cat.default.pos = "outer",
        cat.pos = c(-27, 27, 135),
        cat.dist = c(0.08, 0.08, 0.08),
        cat.fontfamily = "sans",
        rotation = 1,

        margin = 0.1
)

pos_select_file_pdf=file.path(opt$output, "Venn_positive_select.pdf") 
pdf(pos_select_file_pdf, width = 30, height = 30)
grid::grid.newpage()
grid::pushViewport(grid::viewport(x = 0.5, y = 0.5, width = 1, height = 1))
grid::grid.draw(pos_select)
invisible(dev.off())

pos_select_file_svg=file.path(opt$output, "Venn_positive_select.svg") 
svg(pos_select_file_svg, width = 30, height = 30)
grid::grid.newpage()
grid::pushViewport(grid::viewport(x = 0.5, y = 0.5, width = 1, height = 1))
grid::grid.draw(pos_select)
invisible(dev.off())

# dN - dS < 0

genes_ls_zero <- lapply(1:ncol(mat_discrete), function(i) {
  rownames(mat_discrete)[mat_discrete[, i] < 0]
})

names(genes_ls_zero) <- colnames(mat_discrete)

neg_select <- venn.diagram(
        x = genes_ls_zero,
        category.names = names(genes_ls_zero),
        filename = NULL,
        output = TRUE,
        
        # Circles
        lwd = 2,
        lty = 'blank',
        fill = c("firebrick4", "darkorange3", "springgreen4"),
        alpha = 0.4,
        
        # Numbers
        cex = 4,
        fontface = "bold",
        fontfamily = "sans",
        
        # Set names
        cat.cex = 4,
        cat.default.pos = "outer",
        cat.pos = c(-27, 27, 135),
        cat.dist = c(0.08, 0.08, 0.08),
        cat.fontfamily = "sans",
        rotation = 1,

        margin = 0.1
)

neg_select_file_pdf=file.path(opt$output, "Venn_negative_select.pdf") 
pdf(neg_select_file_pdf, width = 30, height = 30)
grid::grid.newpage()
grid::pushViewport(grid::viewport(x = 0.5, y = 0.5, width = 1, height = 1))
grid::grid.draw(neg_select)
invisible(dev.off())

neg_select_file_svg=file.path(opt$output, "Venn_negative_select.svg") 
svg(neg_select_file_svg, width = 30, height = 30)
grid::grid.newpage()
grid::pushViewport(grid::viewport(x = 0.5, y = 0.5, width = 1, height = 1))
grid::grid.draw(neg_select)
invisible(dev.off())