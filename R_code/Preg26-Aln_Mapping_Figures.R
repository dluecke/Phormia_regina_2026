# Preg26-Aln_Mapping_Figures.R
# Code for genome report manuscript of Phormia regina 2026 - Bailey et al
# Analyze read depths by window and chromosome, kmer densities, PAR boundary modeling
# Report read depths by chromosome, PAR boundary model parameters
# Plots of kmer density and read depth by window, alignment between X and Y

library(tidyverse)
library(chngpt) # for modeling PAR/Y boundary
library(cowplot) # for arrangeing plot panels into grids

source("Preg26-FUNCTIONS.R")


# DATA FILE LISTS

# window depth format is LIST$DEPTH$SEX$METHOD
# method in this case is map_strategy.seq_tech
# missing sequences are filled as 0, need to remove as appropriate (eg noY mapping)
INFILES.Preg26.WINDOWS = list(
  n_masked = "Preg_5.21.2026.fasta.windows100kb_nmasked.csv",
  depths = list(
    female = list(full.i1 = "Preg_5.21.2026.PregF.depth_by_windows100kb.tsv",
                  noCtgs.i1 = "Preg_5.21.2026_AllChrs_mt.PregF.depth_by_windows100kb.tsv",
                  noY.i1 = "Preg_5.21.2026_AandX_mt.PregF.depth_by_windows100kb.tsv",
                  k21.i1 = "allFemaleOnly.21mers.list_scaffolds.depth_by_windows100kb.tsv"),
    male = list(full.HiFi = "Preg_5.21.2026.PregM_HiFi.align.depth_by_windows100kb.tsv",
                noCtgs.HiFi = "Preg_5.21.2026_AllChrs_mt.PregM_HiFi.align.depth_by_windows100kb.tsv",
                noY.HiFi = "Preg_5.21.2026_AandX_mt.PregM_HiFi.align.depth_by_windows100kb.tsv",
                full.i1 = "Preg_5.21.2026.PregM.depth_by_windows100kb.tsv",
                noCtgs.i1 = "Preg_5.21.2026_AllChrs_mt.PregM.depth_by_windows100kb.tsv",
                noY.i1 = "Preg_5.21.2026_AandX_mt.PregM.depth_by_windows100kb.tsv",
                k21.i1 = "allMaleOnly.21mers.list_scaffolds.depth_by_windows100kb.tsv"))
)

# mappings to hardmasked assembly handled separately bc n_masked values are different
INFILES.Preg26.masked.WINDOWS = list(
  n_masked = "Preg-26_FINAL.fa.hardmasked.windows100kb_nmasked.csv",
  depths = list(
    female = list(mask.i1 = "Preg-26_FINAL.hardmasked.PregF.depth_by_windows100kb.tsv"),
    male = list(mask.i1 = "Preg-26_FINAL.hardmasked.PregM.depth_by_windows100kb.tsv",
                mask.HiFi = "Preg-26_FINAL.hardmasked.PregM_HiFi.align.depth_by_windows100kb.tsv")
  )
)

# mummer alignment between X and Y, check for PAR
INFILES.Preg26.ALIGN_XY = c("Preg_5.21.2026-ChrX-vs-Preg_5.21.2026-ChrY-c100.coords",
  "Preg_5.21.2026-ChrX.fa.fai", "Preg_5.21.2026-ChrY.fa.fai")


# DATA PROCESSING

# combined single long dataframe with "method" and "sex" columns to track mapping method
df.Windows.Depth.Preg26 = c(
  make_l.dfDepthWindows(
    INFILES.Preg26.WINDOWS$depths,
    INFILES.Preg26.WINDOWS$n_masked
  ),
  make_l.dfDepthWindows(
    INFILES.Preg26.masked.WINDOWS$depths,
    INFILES.Preg26.masked.WINDOWS$n_masked
  )) %>% list_rbind

l.COORDS.Preg26.X_Y = make_l.aln_coords(INFILES.Preg26.ALIGN_XY[1],
                                          INFILES.Preg26.ALIGN_XY[2],
                                          INFILES.Preg26.ALIGN_XY[3])

# ANALYSIS

# Summary statistics 
# average depth per library
df.Preg26.TotalAvgs = 
  df.Windows.Depth.Preg26 %>%
  # remove sequences not used in mapping to avoid spurious 0s
  filter(!str_detect(method, "noY") | 
           ( str_detect(method, "noY") & 
               str_detect(scaffold, "Chromosome") & 
               !(scaffold == "ChromosomeY") )) %>%
  group_by(method, sex) %>% 
  summarize(scaffold = "Total", 
            depth = weighted.mean(depth_w0s, unmasked))

df.Preg.FullChrAvgs =
  df.Windows.Depth.Preg26 %>%
  filter(str_detect(scaffold, "Chromosome|Mitogenome"),
         !(str_detect(method, "noY") & scaffold == "ChromosomeY")) %>% 
  group_by(scaffold, method, sex) %>% 
  summarise(depth = weighted.mean(depth_w0s, unmasked))  %>%
  # add total averages for normalizing X and Y 
  bind_rows(df.Preg26.TotalAvgs) %>%
  pivot_wider(names_from = scaffold, values_from = depth) %>%
  separate_wider_delim(method, delim = ".", names = c("map_strat", "seq_tech")) %>%
  # only reporting read depths, not kmer densities
  filter(map_strat != "k21") %>%
  mutate(
    # factoring for table row ordering
    map_strat = factor(map_strat, levels = c("full", "mask", "noCtgs", "noY")),
         seq_tech = factor(seq_tech, levels = c("HiFi", "i1")),
         sex = factor(sex, levels = c("male", "female")), # HiFi from male
    # normalizing by mapping dataset average
         X_norm = ChromosomeX / Total,
         Y_norm = ChromosomeY / Total,
         mt_norm = Mitogenome / Total) %>%
  arrange(sex, seq_tech, map_strat)


# Output depths table for manuscript
write.csv(df.Preg.FullChrAvgs, file = "Preg26-mapping.csv", row.names = F)


# tracking sequence names and lengths (total/unmasked, use masked version for accurate masked count)
df.Preg26.SeqLens = df.Windows.Depth.Preg26 %>% 
  filter(method == "mask.HiFi") %>%
  group_by(scaffold) %>%
  summarise(total_len = sum(nsites),
            unmasked_len = sum(unmasked)) %>%
  arrange(desc(total_len))


# changepoint modeling for PAR boundary estimates
# X boundary based on female kmers
chngpt_fit.X_kmer = chngptm(
  formula.1 = depth_w0s ~ 1, 
  formula.2 = ~ position, 
  family = "gaussian", 
  type = "step", 
  var.type = "bootstrap", B = 1000,
  data = df.Windows.Depth.Preg26 %>% 
    filter(sex == "female",
           method == "k21.i1",
           scaffold == "ChromosomeX"))
# Y boundary based on male kmers
chngpt_fit.Y_kmer = chngptm(
  formula.1 = depth_w0s ~ 1, 
  formula.2 = ~ position, 
  family = "gaussian", 
  type = "step", 
  var.type = "bootstrap", B = 1000,
  data = df.Windows.Depth.Preg26 %>% 
    filter(sex == "male",
           method == "k21.i1",
           scaffold == "ChromosomeY"))
# X boundary based on female read depth
chngpt_fit.X_Freads = chngptm(
  formula.1 = depth_w0s ~ 1, 
  formula.2 = ~ position, 
  family = "gaussian", 
  type = "step", 
  var.type = "bootstrap", B = 1000,
  data = df.Windows.Depth.Preg26 %>% 
    filter(sex == "female",
           method == "full.i1",
           scaffold == "ChromosomeX",
           # don't include ends so repeat pileups don't skew estimate
           position > 19,
           position < 110))
# X boundary based on male read depth
chngpt_fit.X_Mreads = chngptm(
  formula.1 = depth_w0s ~ 1, 
  formula.2 = ~ position, 
  family = "gaussian", 
  type = "step", 
  var.type = "bootstrap", B = 1000,
  # second in list are male kmers
  data = df.Windows.Depth.Preg26 %>% 
    filter(sex == "male",
           method == "full.i1",
           scaffold == "ChromosomeX",
           # don't include ends so repeat pileups don't skew estimate
           position > 19,
           position < 110))
# Y boundary based on female read depth
chngpt_fit.Y_Freads = chngptm(
  formula.1 = depth_w0s ~ 1, 
  formula.2 = ~ position, 
  family = "gaussian", 
  type = "step", 
  var.type = "bootstrap", B = 1000,
  # second in list are male kmers
  data = df.Windows.Depth.Preg26 %>% 
    filter(sex == "female",
           method == "full.i1",
           scaffold == "ChromosomeY",
           # don't include ends so repeat pileups don't skew estimate
           position > 9,
           position < 50))
# summaries, can access ci boundaries
chngpt_s.X_kmer = summary(chngpt_fit.X_kmer)
chngpt_s.Y_kmer = summary(chngpt_fit.Y_kmer)
chngpt_s.X_Freads = summary(chngpt_fit.X_Freads)
chngpt_s.X_Mreads = summary(chngpt_fit.X_Mreads)
chngpt_s.Y_Freads = summary(chngpt_fit.Y_Freads)


# PLOTTING

# Dotplot of X vs Y alignment
p.alnXY = plot_l.aln_coords(l.COORDS.Preg26.X_Y, 
                       FLIP_AXES = T,
                       SEQLABANGLE = 0, COORD_OFFSET = 0.04,
                       BOUNDARY_COLOR = "darkgrey") +
  # replace default multi-Chr boundary axis labels with single chr, with Mbp labeling
  scale_x_continuous(labels = function(x) x/1e6, name = "ChromosomeX (Mbp)") + 
  scale_y_continuous(labels = function(x) x/1e6, name = "ChromosomeY (Mbp)") + 
  theme(axis.text.x = element_text(face = "plain", color = "black", hjust = 0.5),
        axis.text.y = element_text(face = "plain", color = "black", hjust = 0.5),
        axis.title = element_text(color = "black"))
XYalign_legend = get_legend(p.alnXY)


# Plots for kmers separately on X and Y, used as row on top of read depths
p.Xk = plot_DepthWindows(df.Windows.Depth.Preg26 %>%
                          filter(method == "k21.i1") %>%
                          # replace scaffold name with blank to remove any sequence annotation (second row will have)
                          mutate(scaffold = ifelse(scaffold == "ChromosomeX", " ", scaffold)),
                        # select blanked scaffold name for plot
                        SEQ_LIST = " ",
                        Y_LAB = "kmer density",
                        Y_MIN = 0, Y_MAX = 3,
                        ASSEMBLY_NAME = "Preg_5.21.26",
                        FLIP_SCAF_LAB = T, ALPHA = 0.4,
                        NORMALIZED = F)
p.Yk = plot_DepthWindows(df.Windows.Depth.Preg26 %>%
                           filter(method == "k21.i1") %>%
                           mutate(scaffold = ifelse(scaffold == "ChromosomeY", " ", scaffold)),
                        SEQ_LIST = " ",
                        Y_LAB = "kmer density",
                        Y_MIN = 0, Y_MAX = 3,
                        ASSEMBLY_NAME = "Preg_5.21.26",
                        FLIP_SCAF_LAB = T, ALPHA = 0.4,
                        NORMALIZED = F)

# Plots for unmasked read depths, with aes mapping for shared legend with kmers row
p.X4 = plot_DepthWindows(df.Windows.Depth.Preg26 %>%
                          filter(method == "full.i1") %>%
                          mutate(method = factor(method, levels = c("k21", "full.i1"))),
                        SEQ_LIST = df.Preg26.SeqLens$scaffold[6],
                        Y_LAB = "normalized read depth",
                        ASSEMBLY_NAME = "Preg_5.21.26",
                        FLIP_SCAF_LAB = F, ALPHA = 0.4,
                        Y_MIN = -0.1, Y_MAX = 2) +
  # don't overlap kmer plot shape in separate plots w drop=F (keep factoring with "k21")
  scale_shape_manual(values = c(16, 17), drop = F) +
  scale_linetype_manual(values = c("solid", "dashed"), drop = F)
p.Y3 = plot_DepthWindows(df.Windows.Depth.Preg26 %>% 
                          filter(method == "full.i1") %>%
                          mutate(method = factor(method, levels = c("k21", "full.i1"))),
                        SEQ_LIST = df.Preg26.SeqLens$scaffold[7],
                        ASSEMBLY_NAME = "Preg_5.21.26",
                        FLIP_SCAF_LAB = F, ALPHA = 0.4,
                        Y_MIN = -0.1, Y_MAX = 2) +
  scale_shape_manual(values = c(16, 17), drop = F) +
  scale_linetype_manual(values = c("solid", "dashed"), drop = F) 



# Panel with kmer and read depths for X and Y chromosomes
# drop 0 coord dotted line, not needed with only 1 sequence
p.Xk$layers$geom_vline = NULL
p.Yk$layers$geom_vline = NULL
p.X4$layers$geom_vline = NULL
p.Y3$layers$geom_vline = NULL
# 2x2 plot grid, with Mbp axis labeling and PAR boundaries annotated
p.kmer_depth_vert = plot_grid(
  p.Xk + theme(legend.position = "none", axis.title.x = element_text(hjust = 0.9)) + 
    # Mbp coordinate labeling
    scale_x_continuous(labels = function(x) x/10) + labs(x = NULL) +
    # PAR boundary annotation
    geom_vline(xintercept = chngpt_s.X_kmer$chngpt[1], linetype = "longdash", color = "red") +
    annotate("rect", ymin = -1, ymax = Inf, 
             xmin = chngpt_s.X_kmer$chngpt[3],
             xmax = chngpt_s.X_kmer$chngpt[4],
             fill = "red", alpha = 0.3), 
  p.Yk + theme(legend.position = "none", axis.text.y = element_blank()) + 
    scale_x_continuous(labels = function(x) x/10) + labs(x = NULL, y = NULL) +
    geom_vline(xintercept = chngpt_s.Y_kmer$chngpt[1], linetype = "longdash", color = "blue") +
    annotate("rect", ymin = -1, ymax = Inf, 
             xmin = chngpt_s.Y_kmer$chngpt[3],
             xmax = chngpt_s.Y_kmer$chngpt[4],
             fill = "blue", alpha = 0.3),
  p.X4 + theme(legend.position = "none", axis.title.x = element_text(hjust = 0.9)) + 
    scale_x_continuous(labels = function(x) x/10, name = "Mbp") +
    # PAR boundary with geom_segment instead of vline to not overlap Chr name annotation
    geom_segment(x = chngpt_s.X_Freads$chngpt[1], 
                 xend = chngpt_s.X_Freads$chngpt[1], 
                 y = 0, yend = 3,
                 linetype = "dashed", color = "red") +
    geom_segment(x = chngpt_s.X_Mreads$chngpt[1],
                 xend = chngpt_s.X_Mreads$chngpt[1],
                 y = 0, yend = 3,
                 linetype = "dashed", color = "blue") +
    annotate("rect", ymin = 0, ymax = 3, 
             xmin = chngpt_s.X_Freads$chngpt[3],
             xmax = chngpt_s.X_Freads$chngpt[4],
             fill = "red", alpha = 0.3) +
    annotate("rect", ymin = 0, ymax = 3, 
             xmin = chngpt_s.X_Mreads$chngpt[3],
             xmax = chngpt_s.X_Mreads$chngpt[4],
             fill = "blue", alpha = 0.3), 
  p.Y3 + theme(legend.position = "none", axis.text.y = element_blank()) +
    scale_x_continuous(labels = function(x) x/10) + labs(x="", y=NULL) +
    geom_segment(x = chngpt_s.Y_Freads$chngpt[1],
                 xend = chngpt_s.Y_Freads$chngpt[1], 
                 y = 0, yend = 3,
                 linetype = "dashed", color = "red") +
    annotate("rect", ymin = 0, ymax = 3, 
             xmin = chngpt_s.Y_Freads$chngpt[3],
             xmax = chngpt_s.Y_Freads$chngpt[4],
             fill = "red", alpha = 0.3),
  ncol = 2, rel_widths = c(7,3), rel_heights = c(2,3)
)

# Legend for all figure plots (kmers, depths, alignment)
# plot overlap of reads and kmers, use for legend
p.X3dk = plot_DepthWindows(df.Windows.Depth.Preg26 %>%
                            filter(method %in% c("k21.i1", "full.i1")) %>%
                            # change method names for more legible legend
                            mutate(
                              method = str_replace(method, "k21.i1", "kmers"),
                              method = str_replace(method, "full.i1", "reads"),
                              method = factor(method, levels = c("kmers", "reads"))
                            ),
                          SEQ_LIST = df.Preg26.SeqLens$scaffold[6],
                          Y_LAB = "normalized read depth OR kmer density",
                          ASSEMBLY_NAME = "Preg_5.21.26",
                          FLIP_SCAF_LAB = F, ALPHA = 0.3,
                          Y_MIN = -0.1, Y_MAX = 2) +
  guides(
    shape = guide_legend(title = "Method",
                         order = 2, 
                         override.aes = list(alpha=0.6, size=3, color='black')),
    linetype = guide_legend(title = "Method",
                            order = 2),
    color = guide_legend(title = "Sex", 
                         order = 1)
  )
# sub-legends for multi-panel, split so spacing even with PAR legend
sex_legend = get_legend(p.X3dk + guides(shape = "none", linetype = "none"))
method_legend = get_legend(p.X3dk + guides(color = "none"))

# dummy plot for PAR boundary method legend 
par.legend = ggplot(data.frame(x=1:4, y = 1:4, method = c("kmers", "kmers", "reads", "reads"))) + 
  geom_line(aes(x=x, y=y, linetype = method )) + 
  scale_linetype_manual(values = c("longdash", "dashed")) + 
  theme_bw() +
  guides(linetype = guide_legend(title = "PAR ID")) # paste0("PAR", "\n", "boundary", "\n", "method")))
par_legend = get_legend(par.legend)


dk_par_legend = plot_grid(sex_legend, NULL, method_legend, NULL, par_legend, 
                          ncol = 1, rel_heights = c(1,0.1,1,0.2,1), axis = "l")
p.dk_legend = plot_grid(dk_par_legend, NULL, nrow = 1, rel_widths = c(1, 0.3))
p.XYalign_legend = plot_grid(NULL, XYalign_legend, nrow = 1, rel_widths = c(0.2, 1))
p.legend = plot_grid(NULL, p.dk_legend, p.XYalign_legend, NULL, 
                     ncol = 1, rel_heights = c(0.2,2,1,0.2))


p.SC_kmer_depth = plot_grid(
  p.kmer_depth_vert,
  p.legend,
  p.alnXY + theme(legend.position = "none", plot.margin = margin(t = 8, r=4, b=5, l=0)) +
    geom_vline(xintercept = chngpt_s.X_kmer$chngpt[1] * 10e4, linetype = "longdash") +
    geom_vline(xintercept = chngpt_s.X_Freads$chngpt[1] * 10e4, linetype = "dashed") +
    geom_hline(yintercept = chngpt_s.Y_kmer$chngpt[1] * 10e4, linetype = "longdash") +
    geom_hline(yintercept = chngpt_s.Y_Freads$chngpt[1] * 10e4, linetype = "dashed"),
  nrow = 1, rel_widths = c(16,3,8)
)

pdf(file = "Preg26.FigDL_1.XY-kmer_depth_align.pdf", width = 8, height = 4)
p.SC_kmer_depth
dev.off()


# Supplemental figure - Overlapping Illumina mapping to unmasked X and autosomes with
# different targets: full assembly, only chromosomes (and mt, no unplaced contigs), no Y (only X and autosomes)
p.A2 = plot_DepthWindows(df.Windows.Depth.Preg26 %>% 
                          filter(method %in% c("full.i1", "noCtgs.i1", "noY.i1")) %>%
                          mutate(method = factor(method, levels = c("full.i1", "noCtgs.i1", "noY.i1"))),
                        SEQ_LIST = df.Preg26.SeqLens$scaffold[1:5],
                        ASSEMBLY_NAME = "Preg_5.21.26",
                        Y_LAB = "normalized depth (1Mb window average)",
                        # pool windows to 1Mb
                        POOL_N = 10, 
                        FLIP_SCAF_LAB = F, ALPHA = 0.2)
p.A.legend = get_legend(p.A2)
p.X3b = plot_DepthWindows(df.Windows.Depth.Preg26 %>% 
                           filter(method %in% c("full.i1", "noCtgs.i1", "noY.i1")) %>%
                           mutate(method = factor(method, levels = c("full.i1", "noCtgs.i1", "noY.i1"))),
                         SEQ_LIST = df.Preg26.SeqLens$scaffold[6],
                         Y_LAB = "normalized read depth",
                         ASSEMBLY_NAME = "Preg_5.21.26",
                         FLIP_SCAF_LAB = F, ALPHA = 0.4, 
                         Y_MIN = -0.1, Y_MAX = 2) 
p.X_noYcomp = plot_grid(p.X3b + theme(legend.position = "none", axis.title.x = element_text(NULL)) +
                          scale_x_continuous(labels = function(x) x/10, name = NULL),  
                        p.A.legend, nrow = 1, rel_widths = c(3,0.5))
p.XA_noYcomp = plot_grid(#p.XY_noYcomp, 
  p.X_noYcomp,
  p.A2 + theme(legend.position = "none") + scale_x_continuous(labels = function(x) x/10, name = "Mbp"),
  nrow = 2, rel_heights = c(1,1.5))

pdf(file = "Preg26.FigDL_S1.XA_noYcomp.pdf", width = 7, height = 6)
p.XA_noYcomp
dev.off()

