# Schematic figures for docs/model.qmd. No data: every number here is made up to
# illustrate the model. Base graphics only.
#
#   Rscript scripts/17_model_figures.R      writes docs/model_figs/{quirk,tokens,plate}.png

out <- "docs/model_figs"
dir.create(out, showWarnings = FALSE)
BLUE <- "#0072B2"; ORANGE <- "#D55E00"; GREY <- "grey45"
open_png <- function(name, w, h) {
  png(file.path(out, name), width = w, height = h, units = "in", res = 200)
}

# ---- Step 3: the quirk -----------------------------------------------------------
open_png("quirk.png", 8, 6.4)
par(mfrow = c(2, 2), mar = c(4, 4.8, 2.6, 1), mgp = c(2.3, 0.7, 0), cex = 0.8, las = 1)

# (a) one child, two words
age <- seq(12, 30, 0.1)
theta <- function(t) -3 + 11 * log((t + 0.5) / 18)
onset <- function(th) 18 * exp((th + 3) / 11) - 0.5
plot(age, theta(age), type = "l", lwd = 2, xlab = "age (months)", ylab = "ability and difficulty",
     main = "(a) One child, two words", ylim = c(-7.5, 3.5))
words <- data.frame(delta = c(-2, 0), eps = c(-0.8, 1.2), col = c(BLUE, ORANGE),
                    name = c("word A", "word B"))
for (j in 1:2) with(words[j, ], {
  abline(h = delta, lty = 3, col = col)
  segments(12, delta + eps, onset(delta + eps), delta + eps, col = col, lwd = 2)
  segments(onset(delta + eps), delta + eps, onset(delta + eps), -8, col = col, lty = 2)
  points(onset(delta + eps), delta + eps, pch = 19, col = col)
  text(ifelse(eps < 0, 18.6, 12), delta + eps + ifelse(eps < 0, -0.55, 0.45), adj = 0, col = col,
       cex = 0.9, sprintf("child's threshold, %s (quirk %+.1f)", name, eps))
  text(30, delta + ifelse(eps < 0, 0.4, -0.4), adj = 1, col = col, cex = 0.85,
       sprintf("difficulty of %s", name))
})
text(27.2, theta(27.2) + 0.9, "ability", cex = 0.9)
mtext("onset = where ability crosses the child's threshold", side = 3, line = 0.1, cex = 0.62)

# (b) thresholds across children for one word
x <- seq(-14, 14, 0.05); th0 <- -4
plot(x, dlogis(x, 0, 1), type = "n", xlab = "a child's threshold for this word, minus its difficulty",
     ylab = "share of children", main = "(b) One word, many children")
for (s in c(2.27, 1)) {
  col <- if (s == 1) BLUE else ORANGE
  xs <- x[x <= th0]
  polygon(c(xs, th0), c(dlogis(xs, 0, s), 0), col = adjustcolor(col, 0.35), border = NA)
  lines(x, dlogis(x, 0, s), col = col, lwd = 2)
}
abline(v = th0, lty = 2)
text(th0 - 0.4, 0.2, "a child with\nability 4 below\nthe difficulty", adj = 1, cex = 0.85)
text(3.2, 0.2, "spread 1", col = BLUE, adj = 0, cex = 0.9)
text(6.5, 0.06, "spread 2.27", col = ORANGE, adj = 0, cex = 0.9)
mtext(sprintf("shaded = children who know it at that ability: %.1f%% and %.0f%%",
              100 * plogis(th0), 100 * plogis(th0 / 2.27)), side = 3, line = 0.1, cex = 0.62)

# (c), (d) probability known against the margin
m <- seq(-14, 8, 0.05)
for (logy in c(FALSE, TRUE)) {
  plot(m, plogis(m), type = "n", log = if (logy) "y" else "", ylim = if (logy) c(1e-6, 1) else c(0, 1),
       xlab = "ability minus difficulty", ylab = "",
       main = if (logy) "(d) The same, log scale" else "(c) Probability known",
       yaxt = if (logy) "n" else "s")
  title(ylab = "probability the word is known", line = if (logy) 3.6 else 2.3)
  if (logy) axis(2, at = 10^(-6:0), labels = c("0.0001%", "", "0.01%", "", "1%", "", "100%"),
                 cex.axis = 0.8)
  lines(m, plogis(m), col = BLUE, lwd = 2)
  lines(m, plogis(m / 2.27), col = ORANGE, lwd = 2)
  if (!logy) {
    text(1.5, 0.55, "spread 1", col = BLUE, adj = 0, cex = 0.9)
    text(-7.5, 0.2, "spread 2.27", col = ORANGE, adj = 0.5, cex = 0.9)
  } else {
    abline(v = -10, lty = 3, col = GREY)
    points(c(-10, -10), plogis(-10 / c(1, 2.27)), pch = 19, col = c(BLUE, ORANGE))
    text(-9.6, plogis(-10), sprintf("%.3f%%", 100 * plogis(-10)), col = BLUE, adj = 0, cex = 0.85)
    text(-9.6, plogis(-10 / 2.27) * 0.45, sprintf("%.1f%%", 100 * plogis(-10 / 2.27)), col = ORANGE,
         adj = 0, cex = 0.85)
  }
}
dev.off()

# ---- Steps 5 to 8: the two token streams -----------------------------------------
open_png("tokens.png", 8, 3.3)
par(mar = c(4, 4, 1.2, 1), mgp = c(2.3, 0.7, 0), cex = 0.8, las = 1)
months <- c(8:11, 17:28); onset_m <- 22
adult <- 20 * c(0.6, 0.8, 0.7, 0.9, 1, 1.2, 0.8, 1.1, 1, 0.9, 1.3, 1, 1.1, 0.7, 1.2, 1)   # adult tokens of the word
false <- adult * 0.05 * exp(0.3 * (months - 24) / 6)
real <- ifelse(months >= onset_m, adult * 0.25, 0)
xpos <- c(1:4, 6.5 + 0:11)
plot(NA, xlim = c(0.3, 18.2), ylim = c(0, 11), xaxt = "n", xlab = "age (months)",
     ylab = "expected child-labelled tokens", bty = "l")
rect(xpos - 0.4, 0, xpos + 0.4, false, col = ORANGE, border = NA)
rect(xpos - 0.4, false, xpos + 0.4, false + real, col = BLUE, border = NA)
axis(1, at = xpos, labels = months, cex.axis = 0.85)
abline(v = 5.25, lty = 3, col = GREY)
text(2.5, 10.2, "infant months (step 8):\nfalse tokens only", cex = 0.85)
text(7.6, 10.5, "window (steps 5 to 7)", cex = 0.85)
text(5.25, 5.2, "months 12 to 16\nnot used", srt = 90, cex = 0.75, col = GREY)
segments(11.05, 0, 11.05, 8.6, lty = 2, col = GREY)
text(11.05, 9.3, "onset", cex = 0.85)
text(15, 9.6, "real tokens: only from the onset on", col = BLUE, cex = 0.85)
text(8.2, 3.3, "false tokens:\nevery month, in proportion to\nthe adults' tokens of the word",
     col = ORANGE, cex = 0.85)
dev.off()

# ---- Plate diagram ----------------------------------------------------------------
open_png("plate.png", 8.6, 6.2)
par(mar = c(0, 0, 0, 0))
plot(NA, xlim = c(0, 100), ylim = c(0, 72), asp = 1, axes = FALSE, xlab = "", ylab = "")
r <- 2.6
plate <- function(x0, y0, x1, y1, label, col = "grey30", pos = "br") {
  rect(x0, y0, x1, y1, border = col, lwd = 1.3)
  if (pos == "br") text(x1 - 0.8, y0 + 1.5, label, adj = 1, cex = 0.8, col = col)
  if (pos == "tl") text(x0 + 0.8, y1 - 1.5, label, adj = 0, cex = 0.8, col = col)
}
node <- function(x, y, label, observed = FALSE, fixed = FALSE) {
  symbols(x, y, circles = r, inches = FALSE, add = TRUE, bg = if (observed) "grey75" else "white",
          fg = "black", lty = if (fixed) 2 else 1, lwd = 1.2)
  text(x, y, label, cex = 0.95)
}
edge <- function(x0, y0, x1, y1, from_text = FALSE, col = "black") {
  d <- sqrt((x1 - x0)^2 + (y1 - y0)^2); ux <- (x1 - x0) / d; uy <- (y1 - y0) / d
  s <- if (from_text) 0 else r
  arrows(x0 + s * ux, y0 + s * uy, x1 - r * ux, y1 - r * uy, length = 0.07, col = col, lwd = 1.1)
}
par_text <- function(x, y, label, adj = 0.5) text(x, y, label, cex = 0.95, adj = adj)

plate(30, 3, 72, 69, "lemma w", pos = "br")
plate(2, 19, 76, 51, "child i", pos = "tl")
plate(53, 39.3, 67, 48.7, "administration a", pos = "br")

# child level
node(8, 46, expression(xi[i])); node(8, 39, expression(kappa[i]))
node(19, 42.5, expression(theta[i](t)), fixed = TRUE)
node(19, 34, expression(v[i])); node(19, 25, expression(u[i]))
# lemma level
node(37, 63, expression(z[w])); node(46, 58, expression(delta[w]), fixed = TRUE)
node(56, 64, expression(rho[w]), observed = TRUE)
node(46, 10, expression(psi[w]))
# pair level
node(39.5, 47.6, expression(epsilon[iw])); node(46, 44, expression(T[iw]), fixed = TRUE)
node(60, 44.6, expression(y[iwa]), observed = TRUE)
node(36, 30.5, expression(list(N, pi)), observed = TRUE)
node(46, 35, expression(R[iw])); node(46, 26.5, expression(M[iw]))
node(59, 30.5, expression(K[iw]), observed = TRUE, fixed = TRUE)
node(36, 22.3, expression(K[iw]^0), observed = TRUE)

edge(8, 46, 19, 42.5); edge(8, 39, 19, 42.5); edge(19, 42.5, 46, 44)
edge(37, 63, 46, 58); edge(56, 64, 46, 58); edge(46, 58, 46, 44); edge(39.5, 47.6, 46, 44)
edge(46, 44, 60, 44.6); edge(46, 44, 46, 35)
edge(36, 30.5, 46, 35); edge(36, 30.5, 46, 26.5); edge(36, 30.5, 36, 22.3)
edge(19, 34, 46, 35); edge(19, 25, 46, 26.5); edge(19, 25, 36, 22.3)
edge(46, 10, 46, 26.5); edge(46, 10, 36, 22.3)
edge(46, 35, 59, 30.5); edge(46, 26.5, 59, 30.5)

# global parameters
par_text(14, 60, expression(list(a[c], beta[c], tau))); edge(21, 60, 46, 58, from_text = TRUE)
par_text(64, 57, expression(s[off])); edge(61.5, 56, 46, 44, from_text = TRUE)
par_text(87, 44.6, expression(list(e[0], e[1]))); edge(83, 44.6, 60, 44.6, from_text = TRUE)
par_text(89, 36.5, expression(list(r[0], r[1], gamma[c], b, alpha[r])))
edge(79.5, 36.3, 46, 35, from_text = TRUE)
par_text(88, 12, expression(list(f[0], f[1], h[g], sigma[psi], alpha[f])))
edge(78.5, 12.5, 46, 26.5, from_text = TRUE); edge(78.5, 12, 36, 22.3, from_text = TRUE)

# legend
lx <- 80; ly <- 68
symbols(lx, ly, circles = 1.6, inches = FALSE, add = TRUE, bg = "white"); text(lx + 3, ly, "unobserved", adj = 0, cex = 0.8)
symbols(lx, ly - 4.5, circles = 1.6, inches = FALSE, add = TRUE, bg = "grey75"); text(lx + 3, ly - 4.5, "observed", adj = 0, cex = 0.8)
symbols(lx, ly - 9, circles = 1.6, inches = FALSE, add = TRUE, bg = "white", lty = 2)
text(lx + 3, ly - 9, "fixed by its parents", adj = 0, cex = 0.8)
text(lx - 1.6, ly - 13.5, "no circle: shared parameter", adj = 0, cex = 0.8)
dev.off()
cat("wrote", file.path(out, c("quirk.png", "tokens.png", "plate.png")), "\n")
