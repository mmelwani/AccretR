# Axis labels with at least three digits, and enough to place each label within 1% of the distance between ticks. format() uses scientific notation where it is shorter.
AccretR_axis_labels <- function(ticks){
  spacing <- diff(sort(unique(ticks))) # sort() drops missing values.
  spacing <- if (length(spacing) > 0) min(spacing) else 0 # A single tick gets all of its digits.
  digits <- 3
  while (digits < 15 && any(abs(signif(ticks, digits) - ticks) > 0.01*spacing, na.rm = TRUE)) digits <- digits + 1
  ifelse(is.na(ticks), NA, format(signif(ticks, digits), digits = 15, trim = TRUE))
}

# Histogram of one quantity over all bodies, with its median and mean.
AccretR_histogram <- function(values, label){
  ggplot(data.frame(value = values), aes(x = .data$value)) +
    geom_histogram(bins = 15) +
    geom_vline(aes(xintercept = median(.data$value)), color = "red", linetype = "dashed") +
    geom_vline(aes(xintercept = mean(.data$value)), color = "blue", linetype = "dotdash") +
    scale_x_continuous(labels = AccretR_axis_labels) +
    xlab(label) + theme_bw() + labs(caption = "Red dashed = median; blue dot-dash = mean") +
    theme(plot.margin = margin(5.5, 20, 5.5, 5.5)) # Space on the right for the last label
}

# Multiple plot function from http://www.cookbook-r.com/Graphs/Multiple_graphs_on_one_page_(ggplot2)/
#
# ggplot objects can be passed in ..., or to plotlist (as a list of ggplot objects)
# - cols:   Number of columns in layout
# - layout: A matrix specifying the layout. If present, 'cols' is ignored.
#
# If the layout is something like matrix(c(1,2,3,3), nrow=2, byrow=TRUE),
# then plot 1 will go in the upper left, 2 will go in the upper right, and
# 3 will go all the way across the bottom.
#
AccretR_multiplot <- function(..., plotlist=NULL, file, cols=1, layout=NULL) {
  # Make a list from the ... arguments and plotlist
  plots <- c(list(...), plotlist)

  numPlots = length(plots)

  # If layout is NULL, then use 'cols' to determine layout
  if (is.null(layout)) {
    # Make the panel
    # ncol: Number of columns of plots
    # nrow: Number of rows needed, calculated from # of cols
    layout <- matrix(seq(1, cols * ceiling(numPlots/cols)),
                     ncol = cols, nrow = ceiling(numPlots/cols))
  }

  if (numPlots==1) {
    print(plots[[1]])
    return(invisible(plots[[1]]))

  } else {
    # Set up the page
    grid.newpage()
    pushViewport(viewport(layout = grid.layout(nrow(layout), ncol(layout))))

    # Make each plot, in the correct location
    for (i in 1:numPlots) {
      # Get the i,j matrix positions of the regions that contain this subplot
      matchidx <- as.data.frame(which(layout == i, arr.ind = TRUE))

      print(plots[[i]], vp = viewport(layout.pos.row = matchidx$row,
                                      layout.pos.col = matchidx$col))
    }

    # Capture the assembled page as a grob so it can be reprinted or saved
    # (e.g. via ggsave) after this function returns, instead of being lost
    # as soon as the graphics device closes.
    return(invisible(grid.grab(wrap.grobs = TRUE)))
  }
}
