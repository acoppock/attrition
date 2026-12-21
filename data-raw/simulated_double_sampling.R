# Build data/simulated_double_sampling.rda, the example with an interior delta*.
#
# Run with: source("data-raw/simulated_double_sampling.R")
#
# The design is that of Coppock, Gerber, Green, and Kern (2017): two arms, an
# outcome from 0 to 6, and a second attempt at a random sample of the initial
# nonrespondents in each arm. Initial nonresponse is nonignorable: subjects with
# lower outcomes are less likely to respond.

set.seed(343)

N <- 2000
n_attempt <- 100

Z <- sample(rep(c(0, 1), each = N / 2))
U <- rnorm(N)
Y_0 <- pmin(pmax(round(3 + 1.3 * U), 0), 6)
Y_1 <- pmin(pmax(round(3.4 + 1.3 * U), 0), 6)
Y_star <- ifelse(Z == 1, Y_1, Y_0)

R1 <- rbinom(N, 1, pnorm(0.7 + 0.3 * U))

Attempt <- rep(0, N)
for (z in c(0, 1)) Attempt[sample(which(Z == z & R1 == 0), n_attempt)] <- 1

R2 <- rep(0, N)
R2[Attempt == 1] <- rbinom(sum(Attempt), 1, 0.75)

simulated_double_sampling <- tibble::tibble(
  Z = Z,
  R1 = R1,
  Attempt = Attempt,
  R2 = R2,
  Y = ifelse(R1 == 1 | R2 == 1, Y_star, NA)
)

usethis::use_data(simulated_double_sampling, overwrite = TRUE, compress = "xz")
