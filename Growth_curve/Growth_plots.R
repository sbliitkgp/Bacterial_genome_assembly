#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(rstatix)
  library(ggpubr)
})

setwd('/home/sayak/genome_analysis/salt_tolerance')
df <- read.csv('Estimated_parameter_values.csv')

df <- df %>% 
  mutate(
    NaCl_conc = as.factor(NaCl_conc), 
    Strain = as.factor(Strain)
  )

analyze_and_plot <- function(data, var_name, y_label, prefix) {
  cat("Running analysis for:", var_name, "\n")
  
  form_nacl <- as.formula(paste(var_name, "~ NaCl_conc"))
  form_strain <- as.formula(paste(var_name, "~ Strain"))
  
  # 1. Kruskal-Wallis test: For each strain, across all salt concentrations
  kw_res <- data %>%
    group_by(Strain) %>%
    kruskal_test(form_nacl)
  write.csv(kw_res, paste0(prefix, "_KW_test.csv"), row.names = FALSE)
  
  # 2. Post-hoc Dunn's test: Which combinations of salt concentrations show significant diff?
  dunn_res <- data %>%
    group_by(Strain) %>%
    dunn_test(form_nacl, p.adjust.method = "BH") %>%
    add_significance("p.adj")
  write.csv(dunn_res, paste0(prefix, "_Dunn_test.csv"), row.names = FALSE)
  
  # 3. Mann-Whitney U test: At each salt conc, do the two strains differ?
  mw_res <- data %>%
    group_by(NaCl_conc) %>%
    wilcox_test(form_strain) %>%
    adjust_pvalue(method = "BH") %>%
    add_significance("p.adj")
  write.csv(mw_res, paste0(prefix, "_MWU_test.csv"), row.names = FALSE)
  
  dodge_width <- 0.6
  offset <- dodge_width / 4
  max_val <- max(data[[var_name]], na.rm = TRUE)
  tip_length <- max_val * 0.02

  mw_plot <- mw_res %>%
    filter(p.adj.signif != "ns") %>%
    left_join(
      data %>% 
        group_by(NaCl_conc) %>% 
        summarise(local_max = max(.data[[var_name]], na.rm = TRUE), .groups = "drop"), 
      by = "NaCl_conc"
    ) %>%
    mutate(
      x_num = as.numeric(factor(NaCl_conc, levels = levels(data$NaCl_conc))),
      xmin = x_num - offset, 
      xmax = x_num + offset, 
      y.position = local_max + (max_val * 0.05)
    )

  highest_element <- max(max_val, if(nrow(mw_plot) > 0) max(mw_plot$y.position) else 0)
  safe_starting_height <- highest_element + (max_val * 0.08)

  dunn_dmss5 <- dunn_res %>%
    filter(p.adj.signif != "ns", Strain == "DMSS5") %>%
    mutate(
      group1_num = as.numeric(factor(group1, levels = levels(data$NaCl_conc))),
      group2_num = as.numeric(factor(group2, levels = levels(data$NaCl_conc)))
    )
  
  if (nrow(dunn_dmss5) > 0) {
    hline_data <- dunn_dmss5 %>%
      group_by(group1_num) %>%
      summarise(max_group2_num = max(group2_num), .groups = "drop") %>%
      arrange(group1_num) %>%
      mutate(
        y.position = safe_starting_height + (row_number() * max_val * 0.12),
        x = group1_num - offset,
        xend = max_group2_num - offset
      )
    
    dunn_dmss5_comb <- dunn_dmss5 %>%
      left_join(hline_data %>% select(group1_num, y.position), by = "group1_num") %>%
      mutate(target_x = group2_num - offset)
  }
  
  p <- ggplot(data, aes(x = NaCl_conc, y = .data[[var_name]], color = Strain, fill = Strain)) +
    geom_boxplot(position = position_dodge(width = dodge_width), width = 0.45,
                 outlier.shape = 16, linewidth = 1, alpha = 0.4) + 
    scale_color_manual(
      values = c("DMSS5" = "royalblue3", "NCIB" = "firebrick3"),
      labels = c("DMSS5" = "B. stercoris DMSS5", "NCIB" = "B. subtilis NCIB 3610") 
    ) +
    scale_fill_manual(
      values = c("DMSS5" = "royalblue3", "NCIB" = "firebrick3"),
      labels = c("DMSS5" = "B. stercoris DMSS5", "NCIB" = "B. subtilis NCIB 3610")
    ) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) + 
    labs(x = "NaCl Concentration (% (w/v))", y = y_label) +
    theme_classic() +
    theme(
      legend.position = "right",
      axis.title = element_text(size = 30, face = "bold"),
      axis.text = element_text(size = 22), 
      legend.title = element_text(size = 26, face = "bold"),
      legend.text = element_text(size = 22),
      legend.key.size = unit(1.5, "cm"),
      legend.key.width = unit(2, "cm"),
      panel.grid.major.x = element_line(color = "grey85", linetype = "dashed", linewidth = 0.8)
    ) +
    geom_segment(data = data.frame(x = 1),
                 aes(x = -Inf, y = -Inf, xend = -Inf, yend = -Inf, linetype = "Mann-Whitney U-test"), 
                 color = "black", linewidth = 1, inherit.aes = FALSE) +
    geom_segment(data = data.frame(x = 1),
                 aes(x = -Inf, y = -Inf, xend = -Inf, yend = -Inf, linetype = "Dunn's Test (for DMSS5)"), 
                 color = "royalblue3", linewidth = 1, inherit.aes = FALSE) +
    scale_linetype_manual(
      name = "Significance Tests", 
      values = c("Dunn's Test (for DMSS5)" = "solid", "Mann-Whitney U-test" = "solid")
    ) +
    guides(
      color = guide_legend(order = 1),
      fill = guide_legend(order = 1),
      linetype = guide_legend(order = 2, override.aes = list(color = c("royalblue3", "black")))
    )

  if (nrow(mw_plot) > 0) {
    p <- p + stat_pvalue_manual(
      mw_plot, 
      label = "p.adj.signif", 
      color = "black", 
      tip.length = 0.02, 
      size = 12,
      bracket.size = 1,
      inherit.aes = FALSE
    )
  }

  if (nrow(dunn_dmss5) > 0) {
    p <- p + 
      geom_segment(data = hline_data, 
                   aes(x = x, xend = xend, y = y.position, yend = y.position), 
                   color = "royalblue3", inherit.aes = FALSE, linewidth = 1) +
      geom_segment(data = hline_data, 
                   aes(x = x, xend = x, y = y.position, yend = y.position - tip_length), 
                   color = "royalblue3", inherit.aes = FALSE, linewidth = 1) +
      geom_segment(data = dunn_dmss5_comb, 
                   aes(x = target_x, xend = target_x, y = y.position, yend = y.position - tip_length), 
                   color = "royalblue3", inherit.aes = FALSE, linewidth = 1) +
      geom_text(data = dunn_dmss5_comb,
                aes(x = target_x, y = y.position + (max_val * 0.005), label = p.adj.signif), 
                color = "royalblue3", size = 12, vjust = 0, inherit.aes = FALSE)
  }

  pdf_filename <- paste0(prefix, "_plot.pdf")
  pdf(file = pdf_filename, width = 20, height = 15)
  print(p)
  invisible(dev.off())

  svg_filename <- paste0(prefix, "_plot.svg")
  svg(file = svg_filename, width = 20, height = 15)
  print(p)
  invisible(dev.off())
  
  cat("Successfully saved", pdf_filename, "and associated CSV files.\n")
}

# 1. Growth Rate
analyze_and_plot(
  data = df, 
  var_name = "k_fit", 
  y_label = "Growth rate (1/hr)", 
  prefix = "Growth_rates"
)

# 2. Carrying capacity
analyze_and_plot(
  data = df, 
  var_name = "xmax_fit", 
  y_label = "Maximum biomass concentration (mg/mL)", 
  prefix = "Max_biomass"
)

# 3. Inverse lag time
analyze_and_plot(
  data = df, 
  var_name = "L_fit_inv", 
  y_label = "1 / Lag time (1/hr)", 
  prefix = "Lag_time"
)