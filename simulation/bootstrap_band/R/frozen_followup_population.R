# Fixed additive and nonlinear transport checks. All outcome laws are population laws.
# Nonlinear inverse: x + a*x^3 = u has unique real solution
# x = 2/sqrt(3*a) * sinh(asinh(3*sqrt(3*a)*u/2)/3).
followup_map <- function(x, map=c("additive","nonlinear")) {
  map <- match.arg(map)
  if (map=="additive") x+3 else 3+x+0.1*x^3
}
followup_inverse <- function(y, map=c("additive","nonlinear")) {
  map <- match.arg(map)
  u <- y-3
  if (map=="additive") u else 2/sqrt(0.3)*sinh(asinh(3*sqrt(0.3)*u/2)/3)
}
followup_map_derivative <- function(x,map=c("additive","nonlinear")) {
  map <- match.arg(map)
  if (map=="additive") rep(1,length(x)) else 1+0.3*x^2
}
followup_density <- function(y,map=c("additive","nonlinear")) {
  map <- match.arg(map)
  x <- followup_inverse(y,map)
  dnorm(x)/followup_map_derivative(x,map)
}
followup_original_population <- make_population
followup_original_generate <- generate_panel
make_population <- function(family="shape",rank_margin=.1,copula_control=.9,
  copula_treated=.9,treated_law="continuous",mechanism=3L,map="additive") {
  map <- match.arg(map,c("additive","nonlinear"))
  if (mechanism!=3L) stop("The fixed follow-up studies only skewness (degree 3).")
  pop <- followup_original_population(family,rank_margin,copula_control,
                                     copula_treated,treated_law,mechanism)
  pop$parameters$map <- map
  pop$q1 <- function(p) followup_map(qnorm(p),map)
  pop$p1 <- function(y) pnorm(followup_inverse(y,map))
  pop$density1 <- function(y) followup_density(y,map)
  pop$theta0 <- function(x) followup_map(x,map)
  pop$theta_inverse <- function(y) followup_inverse(y,map)
  # Fixed scale = one outcome unit for BOTH maps, not the nonlinear control SD.
  pop$scale <- 1
  pop
}
generate_panel <- function(n,m,population,alternative="null",delta=0) {
  # The frozen generator supplies independent Gaussian-rank streams and exact
  # polynomial post-period laws. Only the baseline representation changes.
  panel <- followup_original_generate(n,m,population,alternative,delta)
  map <- population$parameters$map
  pre_score <- population$parameters$half_width *
    (2*panel$treated_support_coordinates[,1L]-1)
  panel$treated[,1L] <- population$theta_inverse(3+pre_score)
  panel$treated_ranks[,1L] <- pnorm(panel$treated[,1L])
  panel$treated_ranks[,2L] <- population$p1(panel$untreated_post)
  if (any(panel$treated_ranks<population$parameters$rank_margin-1e-14 |
          panel$treated_ranks>1-population$parameters$rank_margin+1e-14))
    stop("Population interior-rank condition failed.")
  panel$true_transport <- population$theta0(panel$treated[,1L])
  panel$map <- map
  panel
}
