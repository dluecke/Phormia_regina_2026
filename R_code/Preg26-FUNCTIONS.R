# Preg26-FUNCTIONS.R 
# functions used in analysis and figure generation for Phormia regina 2026 genome report

library(tidyverse)
library(RColorBrewer)

# function to link depth windows to unmasked lengths
# and normalize depths by unmasked-weighted average
# for a single dataset
make_dfDepthWindows <- function(INFILE_DEPTH, INFILE_NMASKED){
  # read in csv with total and masked bases per window, calculate unmasked per window
  DF.NMASKED <- read.csv(INFILE_NMASKED, header = F, row.names = 1, 
                         col.names = c('window', 'total', 'masked'))
  DF.NMASKED$unmasked <- DF.NMASKED$total - DF.NMASKED$masked
  
  # read in tsv with average depths per window and number sites used
  DF.DEPTH_IN <- read.csv(INFILE_DEPTH, sep = '\t', header = F,
                          col.names = c('scaffold', 'position',
                                        'window', 'nsites', 'depth'))
  row.names(DF.DEPTH_IN) = DF.DEPTH_IN$window
  # build depth df, treating unobserved windows (present in DF.NMASK) as depth 0
  DF.DEPTH <- data.frame(
    scaffold = rownames(DF.NMASKED) %>% str_split_i(pattern = ":", 1),
    position = rownames(DF.NMASKED) %>% str_split_i(pattern = ":", 2) %>% as.integer(),
    window = row.names(DF.NMASKED),
    nsites = DF.DEPTH_IN[row.names(DF.NMASKED),]$nsites,
    depth = DF.DEPTH_IN[row.names(DF.NMASKED),]$depth,
    unmasked = DF.NMASKED$unmasked,
    row.names = row.names(DF.NMASKED)
  )
  # missing values to 0
  DF.DEPTH[is.na(DF.DEPTH)] = 0
  # account for false or missing 0s in depth average
  DF.DEPTH <- DF.DEPTH %>% filter(unmasked > 0) %>% 
    mutate(depth_w0s = depth * nsites/unmasked, depth)
  # length-weighted average depth
  DEPTH_AVG = weighted.mean(DF.DEPTH$depth_w0s, DF.DEPTH$unmasked)
  # normalize by length-weighed average
  DF.DEPTH <- DF.DEPTH %>% mutate(depth_norm = depth_w0s / DEPTH_AVG)
  
  return(DF.DEPTH)
}

# wrapper for make_df.DepthWindow
# takes list of depth windows L$SEX$METHOD, for reps use eg method1.a, method1.b
# returns list of df.DepthWindow including sex and method columns
make_l.dfDepthWindows <- function(LIST_INFILE_DEPTH, INFILE_NMASKED){
  # lists for reps and sex per file
  v.METHOD = lapply(LIST_INFILE_DEPTH, names) %>% unlist()
  v.SEX = c(rep(names(LIST_INFILE_DEPTH)[1], length(LIST_INFILE_DEPTH[[1]])),
            rep(names(LIST_INFILE_DEPTH)[2], length(LIST_INFILE_DEPTH[[2]])))
  # run make_df.DepthWindows() for each filename in list
  l.DF_DEPTH.WINDOWS = lapply(
    unlist(LIST_INFILE_DEPTH), function(x){
      make_dfDepthWindows(x, INFILE_NMASKED)
    }
  )
  # name list by method
  names(l.DF_DEPTH.WINDOWS) = v.METHOD
  # add method and sex column
  for(i in 1:length(v.METHOD)){
    l.DF_DEPTH.WINDOWS[[i]]$method = v.METHOD[i]
    l.DF_DEPTH.WINDOWS[[i]]$sex = v.SEX[i]
  }
  return(l.DF_DEPTH.WINDOWS)
}


# Functions for plotting windows data

# make the dataframe for plotting, including stacking cumulative coordinates based on seq order
make_dfWindowPlots <- function(DF_WINDOWS, SEQ_LIST, MIN_UNMASKED){
  PLOTDF <- DF_WINDOWS %>% filter(scaffold %in% SEQ_LIST, unmasked >= MIN_UNMASKED)
  OFFSETS <- PLOTDF %>% group_by(scaffold) %>% 
    # highest value per scaffold, add 1 for plot spacing
    summarise(lastpos = max(as.numeric(position)) + 1) %>% arrange(match(scaffold, SEQ_LIST))
  OFFSETS$offset <- (c(0,OFFSETS$lastpos[1:nrow(OFFSETS)-1]) %>% cumsum())
  PLOTDF$offset <- apply(PLOTDF, 1, function(x){
    OFFSETS$offset[OFFSETS$scaffold == x[1]]
  })
  return(PLOTDF)
}

# window points cloud and loess smooth line along scaffold lengths, scaffolds split by dashed vlines
# sex mapped to color
# method mapped to point shape and loess linetype
plot_DepthWindows <- function(DF_WINDOWS, SEQ_LIST, 
                              MIN_UNMASKED = 1000, POOL_N = 1,
                             DROP_OUTLIERS = T, OUTLIER_SDX = 3,
                             NORMALIZED = T, Y_LAB = NULL,
                             ASSEMBLY_NAME, WINDOW_LABEL = "100kb",
                             SPAN=0.4, ALPHA=0.05, 
                             Y_MIN='auto', Y_MAX='auto', FLIP_SCAF_LAB = F){
  # get dataframe for plotting
  PLOTDF <- make_dfWindowPlots(DF_WINDOWS, SEQ_LIST, MIN_UNMASKED)
  
  # call outliers based on normalized depth even when plotting raw depth
  if( DROP_OUTLIERS ){
    PLOTDF <- PLOTDF %>% group_by(scaffold, method) %>% 
      filter(!(abs(depth_norm - median(depth_norm)) > OUTLIER_SDX*sd(depth_norm)) 
             | n() == 1) # keep single observations (otherwise dropped since sd NA)
  }
  
  if(NORMALIZED){
    PLOTDF$depth_plot = PLOTDF$depth_norm
    if(is.null(Y_LAB)){ Y_LAB = "normalized depth" }
  } else {
    # unnormalized but still accounting for N vs true 0s
    PLOTDF$depth_plot = PLOTDF$depth_w0s
    if(is.null(Y_LAB)){ Y_LAB = "read depth" }
  }
  
  # pool if requested
  if( POOL_N > 1 ){
    PLOTDF <- PLOTDF %>% 
      mutate(pool = as.integer(as.numeric(position) / POOL_N)) %>% 
      group_by(scaffold, pool, sex, method) %>% 
      summarise(depth_plot = weighted.mean(depth_plot, unmasked), 
                position = median(as.numeric(position)), 
                offset = max(offset) )
    WINDOW_LABEL = paste0(POOL_N, " pooled ", WINDOW_LABEL)
  }
  
  #  sex color scale (F,M)
  SCALE_VALUES = c('red', 'blue')

  # set Y min and max based on PLOTDF unless set by command call
  if(Y_MIN == 'auto'){
    Y_MIN <- min(PLOTDF$depth_plot)
  }
  if(Y_MAX == 'auto'){
    Y_MAX <- max(PLOTDF$depth_plot)
  }
  
  if(FLIP_SCAF_LAB){
    ANNO_Y = Y_MAX
    ANNO_ANGLE = 90
    ANNO_HJUST = 1
    ANNO_VJUST = 1.1
  } else {
    ANNO_Y = Y_MIN
    ANNO_ANGLE = 0
    ANNO_HJUST = -0.05
    ANNO_VJUST = 0.2
  }
  
  # get names and x-positions for scaffold annotation
  OFFSETS <- PLOTDF %>% group_by(scaffold) %>% summarise(offset=max(offset))
  
  PLOT <- ggplot(PLOTDF, aes(x = as.numeric(position) + offset + 0.5, 
                             y = depth_plot, 
                             color = sex, 
                             shape = method, linetype = method, 
                             lineend = scaffold)) +
    # point cloud
    geom_point(alpha=ALPHA) + 
    # smoothed lines
    geom_smooth(se=F, method = 'loess', span=SPAN) +
    # improve legibility of legend for method
    guides(shape = guide_legend(override.aes = list(alpha=0.6, size=3, color='black')) ) +
    # colors for sex (set above)
    scale_color_manual(values = SCALE_VALUES) +
    # lines and labels for sequences
    geom_vline(xintercept = OFFSETS$offset, color='black', lty=2, linewidth=0.8) +
    annotate("text", label=OFFSETS$scaffold, x=OFFSETS$offset, 
             y = ANNO_Y, angle = ANNO_ANGLE, 
             hjust = ANNO_HJUST, vjust = ANNO_VJUST) +
    # other plot formatting
    coord_cartesian(ylim = c(Y_MIN,Y_MAX)) + 
    theme_light() +
    theme(axis.text.y = element_text(angle = 90, hjust = 0.5)) +
    labs( y = Y_LAB, 
          x = paste0(ASSEMBLY_NAME, " - ", WINDOW_LABEL, " windows, >", 
                     MIN_UNMASKED, " unmasked bp, loess span=", SPAN) )
  
  return(PLOT)
  
}


# ALIGNMENT DOTPLOT FUNCTIONS

# using mummer's coord output format, along with fai index files for seq lengths
#   FAI inputs need sequence ID and length columns, 
# function to list dfs of match coordinates and sequence ref/qry lengths ("breaks")
make_l.aln_coords <- function(COORDSFILE, REF_FAI, QRY_FAI){
  # read coords format, skip first 5 header lines
  df.coords <- read.table(COORDSFILE, stringsAsFactors = F, skip = 5)
  # drop formatting separating columns
  df.coords <- df.coords[,-c(3,6,9,11,14)]
  # rename to work with downstream subsetting/plot functions
  colnames(df.coords) <- c("R1", "R2", "Q1", "Q2", 
                           "ref_length", "qry_length", 
                           "pctID",
                           "ref_SeqName", "qry_SeqName")
  # assign orientation, in coords format reverse matches shown in query start/stop reversal
  df.coords$orientation <- apply(df.coords, 1, FUN = function(x){
    if( as.numeric(x[3]) < as.numeric(x[4]) ){return("forward")}
    if( as.numeric(x[3]) > as.numeric(x[4]) ){return("reverse")}
  })
  
  # "breaks" dfs for tracking sequence lengths
  df.breaksRef <- read.table(REF_FAI)
  df.breaksRef <- df.breaksRef[,c(1,2)] 
  colnames(df.breaksRef) <- c("SeqName", "SeqLength")
  rownames(df.breaksRef) <- df.breaksRef$SeqName
  
  df.breaksQry <- read.table(QRY_FAI)
  df.breaksQry <- df.breaksQry[,c(1,2)]
  colnames(df.breaksQry) <- c("SeqName", "SeqLength")
  rownames(df.breaksQry) <- df.breaksQry$SeqName
  
  return( list(coords = df.coords, breaksRef = df.breaksRef, breaksQry = df.breaksQry, filename = COORDSFILE) )
}


# Function to build a df with subset of coordinates from given sequence names in order given
# Adds column for plotting offset with multiple sequences
# called within plot_l.aln_coords()
make_dfPlotALN <- function(L.COORDS, REFERENCE=NULL, QUERY=NULL, 
                                DROP_EMPTY_SCAFFOLDS=T){
  
  COORDS <- L.COORDS$coords
  BREAKS_REF <- L.COORDS$breaksRef
  BREAKS_QRY <- L.COORDS$breaksQry
  
  # Set default REFERENCE and QUERY based on L.COORDS breaks df 
  if( is.null(REFERENCE) ){
    REFERENCE <- BREAKS_REF$SeqName
  }
  if( is.null(QUERY) ){
    QUERY <- BREAKS_QRY$SeqName
  }
  
  # get matches for qry and reference
  DF.COORDS_SUBSET <- COORDS[ (COORDS$ref_SeqName %in% REFERENCE) & (COORDS$qry_SeqName %in% QUERY) ,]
  
  if( DROP_EMPTY_SCAFFOLDS ){
    REFERENCE <- REFERENCE[ REFERENCE %in% DF.COORDS_SUBSET$ref_SeqName ]
    QUERY <- QUERY[ QUERY %in% DF.COORDS_SUBSET$qry_SeqName ]
  }
  
  # lengths of remaining ref/qry seqs
  LENGTHS_REF <- sapply(REFERENCE, function(x) { as.numeric(BREAKS_REF[x,]$SeqLength) }) 
  LENGTHS_QRY <- sapply(QUERY, function(x) { as.numeric(BREAKS_QRY[x,]$SeqLength) })
  
  # offset start positions for multiple scaffolds
  STARTPOS_REF <- c(1, 1+cumsum(LENGTHS_REF)[-length(LENGTHS_REF)] )
  names(STARTPOS_REF) <- REFERENCE
  STARTPOS_QRY <- c(1, 1+cumsum(LENGTHS_QRY)[-length(LENGTHS_QRY)] )
  names(STARTPOS_QRY) <- QUERY
  
  DF.COORDS_SUBSET$ref_StartPos <- STARTPOS_REF[DF.COORDS_SUBSET$ref_SeqName]
  DF.COORDS_SUBSET$qry_StartPos <- STARTPOS_QRY[DF.COORDS_SUBSET$qry_SeqName]
  
  DF.COORDS_SUBSET$ref_SeqLength <- LENGTHS_REF[DF.COORDS_SUBSET$ref_SeqName]
  DF.COORDS_SUBSET$qry_SeqLength <- LENGTHS_QRY[DF.COORDS_SUBSET$qry_SeqName]

  DF.COORDS_SUBSET[,c('R1','R2')] <- DF.COORDS_SUBSET[,c('R1','R2')] + 
    DF.COORDS_SUBSET$ref_StartPos 
  
  DF.COORDS_SUBSET[,c('Q1','Q2')] <- DF.COORDS_SUBSET[,c('Q1','Q2')] +  
    DF.COORDS_SUBSET$qry_StartPos
  
  return(DF.COORDS_SUBSET)
  
}

# Function to generate dotplot from alignments data
# L.COORDS input is from make_l.aln_coords()
plot_l.aln_coords <- function(L.COORDS, REFERENCE=NULL, QUERY=NULL,
                         TIC_LABELS = FALSE, TIC_COUNT = 40, 
                         DROP_EMPTY_SCAFFOLDS = T, FLIP_AXES = F, COORD_OFFSET = 0.02,
                         LINEWIDTH = 1, ALPHA = 0.25, POINTSIZE = 0.8,
                         SEQLABANGLE = 45, BOUNDARY_COLOR = "slateblue",
                         MAR_T = 25, MAR_R = 5, MAR_B = 5, MAR_L = 10,
                         LAB_REF = "", LAB_QRY = ""){
  
  COORDS <- L.COORDS$coords
  BREAKS_REF <- L.COORDS$breaksRef
  BREAKS_QRY <- L.COORDS$breaksQry
  
  # Set default REFERENCE and QUERY based on full L.COORDS sequence lists (in breaks dfs)
  if( is.null(REFERENCE) ){
    REFERENCE <- BREAKS_REF$SeqName %>% as.character()
  }
  if( is.null(QUERY) ){
    QUERY <- BREAKS_QRY$SeqName %>% as.character()
  }
  
  # filter full coords df for REFERENCE and QUERY seqs
  COORDS <- COORDS[((COORDS$ref_SeqName %in% REFERENCE) & (COORDS$qry_SeqName %in% QUERY)),]

  DF_COORDS <- make_dfPlotALN(L.COORDS = L.COORDS, REFERENCE = REFERENCE, QUERY = QUERY, 
                                   DROP_EMPTY_SCAFFOLDS = DROP_EMPTY_SCAFFOLDS)
  
  if( nrow(DF_COORDS) > 0 ){  
    
    # only plot scaffolds with matches
    REF_STARTPOS <- unique(DF_COORDS$ref_StartPos)
    REF_SEQNAMES <- unique(DF_COORDS$ref_SeqName)
    QRY_STARTPOS <- unique(DF_COORDS$qry_StartPos)
    QRY_SEQNAMES <- unique(DF_COORDS$qry_SeqName)
    REF_MAX = max(DF_COORDS$ref_StartPos + DF_COORDS$ref_SeqLength)
    QRY_MAX = max(DF_COORDS$qry_StartPos + DF_COORDS$qry_SeqLength)
    REF_MIN = 0
    QRY_MIN = 0

    if( FLIP_AXES ){
      XPOS = "top"
      YPOS = "left"
    } else {
      XPOS = "bottom"
      YPOS = "right"
    }
    
    
    p <- ggplot(DF_COORDS, aes(x=R1, y=Q1)) +
      # endpoints of alignment blocks
          geom_point(aes(color=orientation), alpha=ALPHA, size=POINTSIZE) +
          geom_point(aes(x=R2, y=Q2, color=orientation), alpha=ALPHA, size=POINTSIZE) +
      # lines between endpoints
          geom_segment(aes(xend=R2, yend=Q2, color = orientation), linewidth = LINEWIDTH) +
      # main axes labels
          labs(x=LAB_REF, y=LAB_QRY) + 
      # lines separating different sequences
      geom_segment(data = data.frame(x = c(REF_STARTPOS, REF_MAX), xend=c(REF_STARTPOS, REF_MAX), y=QRY_MIN, yend=QRY_MAX), 
                   aes(x=x, xend=xend, y=y, yend=yend), color = BOUNDARY_COLOR, linetype='solid', linewidth=0.25, inherit.aes = F) + 
      geom_segment(data = data.frame(x=REF_MIN, xend=REF_MAX, y = c(QRY_STARTPOS, QRY_MAX), yend = c(QRY_STARTPOS, QRY_MAX)), 
                   aes(x=x, xend=xend, y=y, yend=yend), color = BOUNDARY_COLOR, linetype='solid', linewidth=0.25, inherit.aes = F) +
      # sequence names
      scale_x_continuous(breaks = c(REF_STARTPOS), 
                         labels = c(REF_SEQNAMES), position = XPOS,
                         minor_breaks = NULL) +
      scale_y_continuous(breaks = c(QRY_STARTPOS),
                         labels = c(QRY_SEQNAMES), position = YPOS,
                         minor_breaks = NULL ) + 
      # color by orientation
        # just mapping orientation to color via aes and scale_color_brewer means only-reverse plots use the otherwise "forward" color
        # so set manually to keep consistent, but still use the nice palette
        scale_color_manual(values = c("forward" = brewer.pal(3,"Dark2")[1],
                                      "reverse" = brewer.pal(3,"Dark2")[2])) +
      guides(color = guide_legend(override.aes = list(linewidth = LINEWIDTH))) + 
      theme_minimal() 
    
    # default is refs on horizontal, qrys on vertical, flip on request
      if( FLIP_AXES ){
        p <- p +
          coord_flip(xlim = c( (REF_MIN + COORD_OFFSET*(REF_MAX-REF_MIN)), 
                               (REF_MAX - COORD_OFFSET*(REF_MAX-REF_MIN)) ), 
                     ylim = c( (QRY_MIN + COORD_OFFSET*(QRY_MAX-QRY_MIN)), 
                               (QRY_MAX - COORD_OFFSET*(QRY_MAX-QRY_MIN)) )) 
      } else {
        p <- p +
          coord_cartesian(xlim = c( (REF_MIN + COORD_OFFSET*(REF_MAX-REF_MIN)), 
                                    (REF_MAX - COORD_OFFSET*(REF_MAX-REF_MIN)) ), 
                          ylim = c( (QRY_MIN + COORD_OFFSET*(QRY_MAX-QRY_MIN)), 
                                    (QRY_MAX - COORD_OFFSET*(QRY_MAX-QRY_MIN)) )) 
        
      }
    
    
    return(p +
             # adjust margins, label angles (default 45 to reduce overlap)
             theme(plot.margin = margin(MAR_T, MAR_R, MAR_B, MAR_L), 
                   axis.title.y.right = element_text(angle = 90),
                   axis.text.x = element_text(angle = -SEQLABANGLE, 
                                              hjust = 0, vjust = 0, 
                                              color = BOUNDARY_COLOR, 
                                              face = "bold"), 
                   axis.text.y = element_text(angle = 90-SEQLABANGLE, 
                                              hjust = 0, vjust = 0, 
                                              color = BOUNDARY_COLOR, 
                                              face = "bold") )
           
    )
  } else {
    return(NULL)
  }
}
