# Post hoc check of the extensions of question 10, chosen after the results were read: why D4
# (the distance between species goes up with selection by competition) did not pass. By the
# strength of competition, and in the communities where all six species persist in both settings,
# so that the loss of species does not change the distance. Run from the package root.
script <- readLines("data-raw/q10b_analysis.R")
utils::capture.output(eval(parse(text = script[seq_len(grep("^# Stage 2 ----", script) - 1)])))
for (omega in c(10, 5)) {
  for (v in c("distance", "S", "M", "all_invade")) {
    d <- both(v, omega)
    d$inter <- x$cells$inter[match(d$cell, x$cells$cell)]
    cat("\n", v, ", omega ", omega, ", kernel only (from) and with selection (to)\n", sep = "")
    print(table(d$inter, d$verdict))
    print(stats::aggregate(cbind(from, to) ~ inter, d, mean), digits = 3)
  }
}
six <- stats::aggregate(list(six = x$full$total > 1), x$full[c("cell", "rep", "setting")], all)
m <- merge(merge(x$meas[x$meas$kind == "own", ], six),
           x$settings[c("setting", "omega", "selects", "h2")])
m <- merge(m[m$six & m$h2 > 0 & is.finite(m$omega), ], x$cells[c("cell", "inter")])
by <- c("cell", "rep", "omega", "h2", "inter")
pairs <- merge(m[!m$selects, c(by, "distance")], m[m$selects, c(by, "distance")], by = by,
               suffixes = c("_kernel", "_selects"))
cat("\nDistance where all six species persist in both\n")
print(merge(stats::aggregate(cbind(distance_kernel, distance_selects) ~ h2 + omega + inter,
                             pairs, mean),
            stats::aggregate(list(communities = pairs$rep), pairs[c("h2", "omega", "inter")],
                             length)), digits = 3)
