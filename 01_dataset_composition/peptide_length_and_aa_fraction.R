library(ggplot2)

color_toxin <- "#f4b183"
color_nontoxin <- "#b3c6e6"
n_toxin <- "9,865"
n_nontoxin <- "16,352"

nature_theme <- theme_classic(base_size = 11, base_family = "sans") +
  theme(
    axis.line = element_line(linewidth = 0.5, color = "black"),
    axis.ticks = element_line(linewidth = 0.5, color = "black"),
    axis.ticks.length = unit(3, "pt"),
    axis.title = element_text(size = 10, face = "bold", color = "black"),
    axis.text = element_text(size = 9, color = "black"),
    plot.title = element_text(size = 11, face = "bold", hjust = 0.5),
    legend.text = element_text(size = 8.5),
    legend.title = element_blank(),
    plot.margin = margin(10, 12, 10, 10)
  )

bins <- seq(5, 100, by = 5)
df_len_toxic <- data.frame(
  length = bins,
  freq = c(0.8, 4.8, 6.7, 3.7, 6.6, 7.3, 6.9, 2.8, 2.7, 8.0, 7.8, 8.6, 7.4, 7.7, 6.9, 2.9, 1.7, 1.5, 1.2, 1.0),
  type = paste0("Toxic (n=", n_toxin, ")")
)

df_len_nontoxic <- data.frame(
  length = bins,
  freq = c(10.0, 9.8, 6.2, 5.0, 3.7, 3.0, 2.5, 3.4, 2.6, 3.3, 4.2, 3.9, 4.7, 4.4, 4.5, 5.0, 15.0, 5.4, 5.0, 4.8),
  type = paste0("Non-toxic (n=", n_nontoxin, ")")
)

df_length <- rbind(df_len_toxic, df_len_nontoxic)
df_length$type <- factor(df_length$type, levels = c(paste0("Toxic (n=", n_toxin, ")"), paste0("Non-toxic (n=", n_nontoxin, ")")))

p_a <- ggplot(df_length, aes(x = length, y = freq, color = type)) +
  geom_step(linewidth = 0.9, direction = "mid") +
  scale_color_manual(values = c(color_toxin, color_nontoxin)) +
  scale_x_continuous(breaks = seq(0, 100, by = 20), limits = c(5, 100)) +
  scale_y_continuous(breaks = seq(0, 16, by = 2), limits = c(0, 16), expand = c(0, 0)) +
  labs(
    title = "Length distribution",
    x = "Peptide length (aa)",
    y = "Per-bin frequency (%)"
  ) +
  nature_theme +
  theme(
    legend.position = c(0.45, 0.88),
    legend.background = element_rect(fill = "transparent", color = NA)
  )

ggsave("Figure_A_Length_Distribution.pdf", plot = p_a, width = 5.0, height = 4.2, units = "in")
ggsave("Figure_A_Length_Distribution.png", plot = p_a, width = 5.0, height = 4.2, units = "in", dpi = 300)

aa_names <- c("A (Ala)", "C (Cys)", "D (Asp)", "E (Glu)", "F (Phe)", "G (Gly)",
              "H (His)", "I (Ile)", "K (Lys)", "L (Leu)", "M (Met)", "N (Asn)",
              "P (Pro)", "Q (Gln)", "R (Arg)", "S (Ser)", "T (Thr)", "V (Val)",
              "W (Trp)", "Y (Tyr)")

freq_tox <- c(6.2, 11.0, 4.9, 4.7, 3.5, 7.2, 1.7, 3.7, 6.2, 8.3, 2.6, 4.0, 4.8, 2.5, 5.2, 6.1, 5.1, 5.3, 1.4, 2.8)
freq_non <- c(8.1,  2.0, 4.6, 6.5, 3.8, 8.8, 1.9, 4.8, 7.6, 9.6, 2.2, 3.0, 4.4, 3.6, 6.0, 6.6, 4.8, 7.0, 0.8, 2.0)

df_aa <- data.frame(
  AminoAcid = rep(aa_names, 2),
  Frequency = c(freq_tox, freq_non),
  Group = rep(c("Toxic", "Non-toxic"), each = 20)
)
df_aa$AminoAcid <- factor(df_aa$AminoAcid, levels = aa_names)
df_aa$Group <- factor(df_aa$Group, levels = c("Toxic", "Non-toxic"))

p_b <- ggplot(df_aa, aes(x = AminoAcid, y = Frequency, fill = Group)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.75), width = 0.65, color = "black", linewidth = 0.25) +
  scale_fill_manual(values = c("Toxic" = color_toxin, "Non-toxic" = color_nontoxin)) +
  scale_y_continuous(breaks = seq(0, 12, by = 2), limits = c(0, 12.5), expand = c(0, 0),
                     labels = function(x) paste0(x, "%")) +
  labs(
    title = "Amino acid composition",
    x = "Amino acid",
    y = "Frequency (%)"
  ) +
  nature_theme +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8.5),
    legend.position = "top",
    legend.justification = "right",
    legend.key.size = unit(9, "pt")
  )

ggsave("Figure_B_Amino_Acid_Composition.pdf", plot = p_b, width = 6.8, height = 4.2, units = "in")
ggsave("Figure_B_Amino_Acid_Composition.png", plot = p_b, width = 6.8, height = 4.2, units = "in", dpi = 300)
