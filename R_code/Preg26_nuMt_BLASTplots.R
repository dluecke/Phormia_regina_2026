# Preg-Y_nuMt_BLASTplots.R
# plots blast hits of mitogenome onto P. reg Y chromosome

library(tidyverse)
library(scales)

setwd("C:/Users/david.luecke/Code/R-Fly_Comparative_Genomics/Preg_mapping")

df.Preg_mtBLAST = read.table("Preg-26.mitogenome-Preg_5.21.2026-blastn.out6")

# total match length per sequence
df.Preg_mtBLAST.summary = 
  df.Preg_mtBLAST %>%
  group_by(V2) %>%
  summarise(matches = n(),
            length_sum = sum(V4),
            avg_ID = weighted.mean(V3, V4))

write.csv(df.Preg_mtBLAST.summary, file = "Preg26_mtBLAST_summary.csv", row.names = F)

# buffer the coordinates by 100kb to keep the plot axes from being too stretched
df.coord_buffers = 
  df.Preg_mtBLAST %>% 
  group_by(V2) %>%
  summarize(minA = min(V9), 
            maxA = max(V9), 
            minB = min(V10), 
            maxB = max(V10),
            .groups = "drop") %>%
  rowwise() %>%
  mutate(min = min(minA, minB),
         max = max(maxA, maxB),
         min_buffered = min - 1e5,
         max_buffered = max + 1e5) %>% 
  select(V2, min_buffered, max_buffered)
# add buffer columns
df.Preg_mtBLAST = df.Preg_mtBLAST %>%
  # drop query column, all same and makes join cleaner
  select(-V1) %>%
  left_join(df.coord_buffers, by = "V2")

p.Preg_NUMT.facet =
  ggplot(df.Preg_mtBLAST %>% filter(str_detect(V2, "Chromosome")),
         aes(x=V9/1e6, xend=V10/1e6,
             y=V7/1e3, yend=V8/1e3,
             alpha = V3
         )
  ) +
  geom_segment(linewidth = 1, color = "navy") +
  geom_blank(aes(x = min_buffered/1e6)) + 
  geom_blank(aes(x = max_buffered/1e6)) + 
  scale_alpha(range = c(0.2, 1),
              name = "ID %") +
  scale_x_continuous(breaks = pretty_breaks(n = 3)) +
  labs(y="mt (kb)",
       x= expression(paste(italic("P. regina"), " Chromosome (Mb)"))) +
  theme_bw() + 
  facet_grid(~ V2, 
             scales = "free_x")

# just the X chromosome
p.Preg.X_NUMT = 
  ggplot(df.Preg_mtBLAST %>% filter(V2 == "ChromosomeX"),
         aes(x=V9/1e6, xend=V10/1e6,
             y=V7/1e3, yend=V8/1e3, 
             alpha = V3
         )
  ) + 
  geom_segment(linewidth = 1, color = "navy") +
  scale_alpha(range = c(0.2, 1),
              name = "ID %") +
  labs(y="mt (kb)", 
       x= expression(paste(italic("P. regina"), " Chromosome X (Mb)"))) +
  theme_bw()

# just the Y chromosome
p.Preg.Y_NUMT = 
  ggplot(df.Preg_mtBLAST %>% filter(V2 == "ChromosomeY"),
       aes(x=V9/1e6, xend=V10/1e6,
           y=V7/1e3, yend=V8/1e3, 
           #color = sign(V10-V9) %>% factor, 
           alpha = V3
           #size = V4
          # , size = V3
       )
  ) + 
  geom_segment(linewidth = 1, color = "navy") +
#  scale_size(range = c(0,1),
#             name = "ID") +
  scale_alpha(range = c(0.2, 1),
              name = "ID %") +
  labs(y="mt (kb)", 
       x= expression(paste(italic("P. regina"), " Chromosome Y (Mb)"))) +
  #guides(#alpha = guide_legend(title = "ID"),
         #color = guide_legend(title = "orientation"),
         #size = guide_legend(title = "length")
   #       size = guide_legend(title = "ID")) +
  theme_bw()

pdf(file = "Preg26_nuMt.pdf", width = 8, height = 1.5)
p.Preg_NUMT.facet
p.Preg.Y_NUMT
p.Preg.X_NUMT
dev.off()
