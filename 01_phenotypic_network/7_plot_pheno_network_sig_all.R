library(tidyverse)
library(igraph)
library(tidygraph)
library(ggraph)
library(PheWAS)
library(viridis)
library(ggforce) 
library(purrr)
library(data.table)
library(tidyverse)
library(GenomicSEM)
library(data.table)
library(corrplot)
library(igraph)
library(ggcorrplot)






#add phecode numbers
test_aou = fread("dep_network_aou_sig_all")
dep_aou = fread("dep_network_aou_sig_all") %>% filter(Trait2 %in% test_aou$Trait2) 
load("cormat_uncombined_aou.Rdata")
cormat_aou_sub = cormat[rownames(cormat) %in% c("Major depressive disorder",dep_aou$Trait2),colnames(cormat) %in% c("Major depressive disorder",dep_aou$Trait2)]
dim(cormat_aou_sub)

# 1a) Melt your correlation matrix into a long edge list

edges <- as.data.frame(
  as.table(cormat_aou_sub),
  stringsAsFactors = FALSE     # <---- here
) %>%
  set_names(c("from","to","cor")) %>%
  filter(from < to) %>% arrange(from,to)            # now from/to are character



dep_ukb = fread("dep_network_ukb_sig_all")
load("cormat_uncombined_ukb.Rdata")
cormat_ukb_sub = cormat[rownames(cormat) %in% c("Major depressive disorder",dep_ukb$Trait2),colnames(cormat) %in% c("Major depressive disorder",dep_ukb$Trait2)]
dim(cormat_ukb_sub)


rownames(cormat_ukb_sub)[2] = colnames(cormat_ukb_sub)[2] = "Hyperlipidemia"
rownames(cormat_ukb_sub)[26] = colnames(cormat_ukb_sub)[26] = "Obstructive sleep apnea"


edges_ukb <- as.data.frame(
  as.table(cormat_ukb_sub),
  stringsAsFactors = FALSE     # <---- here
) %>%
  set_names(c("from","to","cor")) %>%
  filter(from < to) %>% arrange(from,to)            # now from/to are character



edges_merge  = merge(edges,edges_ukb,by = c("from","to"),all.x = TRUE, all.y = TRUE)

edges <- edges_merge %>%
  mutate(
    # Fisher z‐transform
    z.aou   = atanh(cor.x),
    z.ukb   = atanh(cor.y),
    # degrees of freedom ≈ n − 3
    w.aou   = 133899 - 3,
    w.ukb   = 284460 - 3,
    # weighted average on the z‐scale
    z.comb  = (z.aou * w.aou + z.ukb * w.ukb) / (w.aou + w.ukb),
    # back‐transform to r
    cor     = tanh(z.comb)
  ) %>%
  select(from, to, cor)


thred_aou <- 0.1248841
thred_ukb <- 0.0750123

n_aou <- 133899  
n_ukb <- 284460  

z_aou <- atanh(thred_aou)
z_ukb <- atanh(thred_ukb)

w_aou <- n_aou - 3
w_ukb <- n_ukb - 3

z_comb <- (z_aou * w_aou + z_ukb * w_ukb) / (w_aou + w_ukb)

thred_comb_meta <- tanh(z_comb)


edges <- edges %>% 
  filter(abs(cor) >= thred_comb_meta)




# 1) Pivot to wide
cor_mat <- edges %>%
  pivot_wider(
    names_from  = to,
    values_from = cor
  ) %>%
  column_to_rownames("from") %>%
  as.matrix()

# 2) Make it symmetric and fill diagonal = 1
all_nodes <- union(rownames(cor_mat), colnames(cor_mat))
cor_mat_full <- matrix(NA,
                       nrow = length(all_nodes),
                       ncol = length(all_nodes),
                       dimnames = list(all_nodes, all_nodes))

# fill in the upper‐triangle from your wide matrix
cor_mat_full[rownames(cor_mat), colnames(cor_mat)] <- cor_mat

# mirror lower‐triangle
cor_mat_full[lower.tri(cor_mat_full)] <- t(cor_mat_full)[lower.tri(cor_mat_full)]

# set diagonal to 1
diag(cor_mat_full) <- 1

# now cor_mat_full is your correlation matrix
cor_mat_full[is.na(cor_mat_full)]=0


# names to remove
exclude <- c("Altered mental status", "Hypovolemia","Alcohol-related disorders")

# Option 1: logical indexing
cor_mat_full <- cor_mat_full[!rownames(cor_mat_full) %in% exclude,
             !colnames(cor_mat_full) %in% exclude]


ggcorrplot(
  cor_mat_full,
  hc.order      = TRUE,            # ← turn on hierarchical clustering
  hc.method     = "average",      # ← optional: "complete", "average", "ward.D2", etc.
  type          = "upper",
  lab           = TRUE,
  lab_size      = 3,
  method        = "square",
  colors        = c("navy", "white", "firebrick3"),
  outline.color = "grey80",
  ggtheme       = theme_minimal(base_size = 12),
  title         = "Phenotypic Correlation Heatmap",
  legend.title  = "Correlation"
) + 
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid  = element_blank()
  )


save(cor_mat_full, file = "cor_mat_pheno.Rdata")



rm(list = setdiff(ls(), "edges"))
#upper 1% of sig correlation derived from weight average of all of us and ukb 



# Build an igraph object
g <- graph_from_data_frame(edges, directed = FALSE)


# Attach node attributes (e.g. a 'category' for each disease code)

V(g)$category <- pheinfo$group[ match(V(g)$name, pheinfo$description) ]
V(g)$name[which(is.na(V(g)$category))]

#[1] "Diarrhea", "Constipation"                                      
#[3] "Other nonspecific findings on examination of urine" "Flatulence"                                        
#[5] "Presbyopia"   

#V(g)$category[which(is.na(V(g)$category))] = c("digestive","digestive","genitourinary","digestive","sense organs")
V(g)$category[which(is.na(V(g)$category))] = c("digestive")

# 1) Louvain community detection
set.seed(999)
louvain_comm <- cluster_louvain(g, weights = abs(E(g)$cor))
V(g)$community <- membership(louvain_comm)


# Test for 50 runs of clustering, find the most common assignment of each nodes 
# n_runs <- 50
# all_memberships <- matrix(0, vcount(g), n_runs)
# 
# for(i in 1:n_runs) {
#   comm <- cluster_louvain(g, weights = abs(E(g)$cor))
#   all_memberships[, i] <- membership(comm)
# }
# 
# # Find most frequent community assignment for each node
# consensus_membership <- apply(all_memberships, 1, function(x) {
#   as.numeric(names(sort(table(x), decreasing = TRUE)[1]))
# })
# 
# V(g)$community <- consensus_membership


# observed modularity
Q_obs <- modularity(louvain_comm)
cat("Observed modularity Q =", Q_obs, "\n")

# 2) Q‑test (degree‑preserving permutation test)
set.seed(999)
n_perm <- 1000        # e.g. 500 or 1,000 permutations
Q_null <- numeric(n_perm)

for(i in seq_len(n_perm)) {
  # rewire preserving the degree sequence
  g_null <- rewire(
    g,
    with = keeping_degseq(niter = ecount(g) * 5)  # 5× edges is usually enough
  )
  # run Louvain on the null graph
  comm_null <- cluster_louvain(g_null, weights = abs(E(g_null)$cor))
  Q_null[i] <- modularity(comm_null)
}


# 3) p‑value: fraction of null‑Qs ≥ observed Q
p_val <- mean(Q_null >= Q_obs)
cat("Permutation p‑value =", p_val, "\n")


if(p_val == 0){
  p_val = 1/n_perm
}


# 4) Plot null distribution
hist(Q_null,
     breaks = 30,
     main   = "Null distribution of Louvain modularity",
     xlab   = "Modularity Q",
     col    = "lightgray",
     border = "white")
abline(v = Q_obs, col = "red", lwd = 2)
legend("topright",
       legend = sprintf("Observed Q = %.3f\np < %.3f", Q_obs, p_val),
       bty    = "n")


# Save high-resolution histogram for supplementary materials
png("modularity_null_distribution.png", 
    width = 3000, height = 2400, res = 300, units = "px")

# Create the histogram
hist(Q_null,
     breaks = 30,
     main   = "Null distribution of Louvain modularity",
     xlab   = "Modularity Q",
     col    = "lightgray",
     border = "white",
     cex.main = 1.5,   # Larger title
     cex.lab = 1.3,    # Larger axis labels
     cex.axis = 1.2)   # Larger axis tick labels

# Add vertical line for observed value
abline(v = Q_obs, col = "red", lwd = 3)

# Add legend with larger text
legend("topright",
       legend = sprintf("Observed Q = %.3f\np < %.3f", Q_obs, p_val),
       bty = "n",
       cex = 1.3,     # Larger legend text
       text.col = "black")

dev.off()


# Convert to a tidygraph for ggraph
tg <- as_tbl_graph(g)

# ——————————————
# 1. Convert to tidygraph and clean up
tg <- as_tbl_graph(g) %>% 
  activate(nodes) %>% 
  filter(!is.na(category))     # drop nodes with missing category

# 2. Compute degree and pick top 50 for labeling
tg <- tg %>% 
  mutate(degree = centrality_degree())
top50 <- tg %>% 
  activate(nodes) %>% 
  as_tibble() %>% 
  arrange(desc(degree)) %>% 
  slice_head(n = 50) %>% 
  pull(name)

# ——————————————
# 3. Plot
ggraph(tg, layout = "fr") +
  # edges
  geom_edge_link(aes(alpha = abs(cor)), colour = "grey70") +
  scale_edge_alpha(range = c(0.2, 0.8)) +
  
  # nodes: size ∝ degree, color ∝ category
  geom_node_point(aes(color = category, size = degree), alpha = 1) +
  scale_color_viridis_d(option = "D", na.value = "grey50") +
  
  # make the min radius = 3, max radius = 20
  scale_size_continuous(
    range = c(8, 15),
    guide = guide_legend(title = "Degree")
  ) +
  
  # labels (only for top50)
  geom_node_text(
    aes(label = ifelse(name %in% top50, name, "")),
    repel        = TRUE,
    max.overlaps = Inf,
    size         = 4
  ) +
  
  theme_void() +
  theme(
    legend.position = "right",
    legend.title    = element_text(size = 10),
    legend.text     = element_text(size = 8)
  )


tg <- tg %>%
  activate(nodes) %>%
  mutate(community = as.factor(community))

frl <- create_layout(
  tg,
  layout  = "fr",
  niter   = 1e4,                      # more iterations
  area    = vcount(tg)^2 * 50,       # huge area → more spread
  repulse = vcount(tg) * 20          # much stronger repulsion
)


ggraph(frl) +
  
  # 1) edges
  geom_edge_link(aes(alpha = abs(cor)), colour = "grey70") +
  scale_edge_alpha(range = c(0.2, 0.8)) +
  
  # 2) community hulls
  geom_mark_hull(
    aes(x = x, y = y, group = community, fill = community),
    expand = unit(0.5, "mm"),
    alpha  = 0.15,
    colour = NA,concavity = 10
  ) +
  
  # 3) nodes: size ∝ degree, outline & fill by community
  geom_node_point(aes(size = degree, color = category), fill = "white", stroke = 0.5) +
  scale_color_viridis_d(option = "D", name = "Community") +
  scale_size_continuous(range = c(8, 15), guide = guide_legend(title = "Degree")) +
  
  # 4) labels (only top50)
  geom_node_text(
    aes(label = ifelse(name %in% top50, name, "")),
    repel        = TRUE,
    max.overlaps = Inf,
    size         = 4
  ) +
  
  # 5) clean up
  theme_void() +
  theme(
    legend.position = "right",
    legend.title    = element_text(size = 10),
    legend.text     = element_text(size = 8)
  )






#set.seed(42)

# 1) Compute individual layouts per community
tg_nodes <- tg %>% activate(nodes)
comms <- tg_nodes %>% pull(community) %>% unique()

layouts_list <- map(comms, function(comm) {
  subgraph <- tg %>%
    activate(nodes) %>%
    filter(community == comm) %>%
    as.igraph()
  
  layout_sub <- layout_with_kk(subgraph)
  
  tibble(
    name = V(subgraph)$name,
    community = comm,
    x = layout_sub[, 1],
    y = layout_sub[, 2]
  )
})

# Combine all into final_layout
definal_layout <- bind_rows(layouts_list)

# 2) Compute bounding boxes and place communities in a 2×2 grid
# first, combine individual layouts into final_layout
final_layout <- bind_rows(layouts_list)

# compute per-community bounding boxes
bboxes <- final_layout %>%
  group_by(community) %>%
  summarize(
    xmin = min(x), xmax = max(x),
    ymin = min(y), ymax = max(y)
  )

# padding between clusters
pad <- 1.8

# extract bboxes for reference
bb1 <- bboxes %>% filter(community == 1)
bb2 <- bboxes %>% filter(community == 2)
bb3 <- bboxes %>% filter(community == 3)

# define shifts for each community
shifts <- tibble(
  community = as.factor(c(1, 2, 3, 4)),
  shift_x = c(
    bb1$xmax*0.2 - bb2$xmin*0.2 + pad,    # place 1 to the right of 2
    0,
    0,                             # 3 below 1
    bb1$xmax*0.5- bb2$xmin*0.1 + pad     # 4 to the right of 3
  ),
  shift_y = c(
    0,
    0,
    1.2*(bb1$ymin*0.01 - bb3$ymax*0.01 - pad),     # place 3 below 1
    1.1*(bb1$ymin*0.25 - bb3$ymax*0.25 - pad)      # place 4 below 2
  )
)

# apply shifts to final_layout
final_layout <- final_layout %>%
  left_join(shifts, by = "community") %>%
  mutate(
    x = x*1 + shift_x,
    y = y*1 + shift_y
  ) %>%
  select(-shift_x, -shift_y)


# Merge layout back into tidygraph
layout_tg <- tg %>%
  activate(nodes) %>%
  left_join(final_layout, by = c("name", "community"))

# 3) Plot using manual layout coordinates
p = ggraph(layout_tg, layout = "manual",
       x = layout_tg %>% activate(nodes) %>% pull(x),
       y = layout_tg %>% activate(nodes) %>% pull(y)) +
  
  # edges with no legend
  # Map both alpha and width to the correlation
  geom_edge_link(
    aes(alpha = abs(cor), width = abs(cor)), 
    colour = "grey80", 
    show.legend = FALSE
  ) +
  
  # Strictly control the minimum and maximum transparency
  scale_edge_alpha(range = c(0.05, 0.8)) + 
  
  # Strictly control the minimum and maximum thickness
  scale_edge_width(range = c(0.65)) +  
  # hulls for communities, with legend
  geom_mark_hull(
    aes(x = x, y = y, group = community, fill = as.factor(community)),
    expand    = unit(3, "mm"),
    radius    = unit(10, "mm"),   # round the sharp corners
    alpha     = 0.15,
    colour    = NA,
    concavity = 2
  ) +
  scale_fill_viridis_d(
    name = "Community",
    option = "D"
  ) +
  
  # nodes colored by category, with legend
  geom_node_point(
    aes(size = degree, color = category),
    fill   = "white",
    stroke = 0.5
  ) +
  scale_color_viridis_d(
    name   = "Category",
    option = "D",
    alpha = 0.6
  ) +
  
  # remove size legend
  scale_size(range = c(8, 15), guide = "none") +
  
  # labels for top50
  geom_node_text(
    aes(label = ifelse(name %in% top50, name, "")),
    repel        = TRUE,
    max.overlaps = Inf,
    size         = 4
  ) +
  
  theme_void() +
  theme(
    legend.position = "right",
    legend.title    = element_text(size = 15),
    legend.text     = element_text(size = 12)
  )

p


sz_in <- grDevices::dev.size("in")


ggsave(
  filename = "../../manuscript/figures/main_figures/phenotypic_network.pdf",
  plot     = p,
  width    = 14.590476,       
  height   = 7.428571,       
  units    = "in",
  dpi      = 600,            # dots per inch
  device   = "pdf"
)



ggsave(
  filename = "../../manuscript/figures/main_figures/phenotypic_network.png",
  plot     = p,
  width    = 14.590476,        
  height   = 7.428571,        
  units    = "in",
  dpi      = 600,             
  device   = "png",
  bg       = "white"  # This forces the background to be white
)
