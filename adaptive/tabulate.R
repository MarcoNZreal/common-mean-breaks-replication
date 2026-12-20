# Create the tabular fragment after running summarize.R.
a <- read.csv("adaptive-summary.csv")
fmt <- function(x) formatC(x, digits=3,format="f")
lines <- c("\\begin{tabular}{lrrrrrrr}\\toprule",
           " & & \\multicolumn{2}{c}{energy retained} & \\multicolumn{4}{c}{exact date} \\\\",
           "\\cmidrule(lr){3-4}\\cmidrule(lr){5-8}",
           "Jumps & $r_T^\\star$ & $H$ & $H'$ & $H$ & $H'$ & pooled & oracle \\\\ \\midrule")
for (i in seq_len(nrow(a))) {
  if (i>1 && a$profile[i]!=a$profile[i-1]) lines <- c(lines,"\\midrule")
  z <- unlist(a[i,c("retained","retained.short","adaptive","short","pooled","oracle")])
  lines <- c(lines,paste0(paste(c(a$profile[i],a$r[i],fmt(z)),collapse=" & ")," \\\\"))
}
writeLines(c(lines,"\\bottomrule\\end{tabular}"),"tab_adaptive.tex")
