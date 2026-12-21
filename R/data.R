#' Perceived polarization under double sampling
#'
#' A two-wave survey experiment on Amazon Mechanical Turk, replicating
#' Levendusky and Malhotra (2016) and reported as the application in Coppock,
#' Gerber, Green, and Kern (2017). Subjects read a news article describing the
#' electorate either as sharply divided (the polarized condition) or as focused
#' on common ground (the moderate condition). Outcomes were measured immediately
#' in Wave 1 and again in a Wave 2 survey ten days later.
#'
#' Wave 2 is where the attrition happens, and it is what makes the data useful
#' here. Of the 1,980 subjects, 1,444 responded in Wave 2. Exactly 50
#' nonrespondents were then drawn at random from each condition and offered
#' $4.00 rather than the original $1.00 to participate. Of those 100 subjects,
#' 72 completed the survey. The follow-up sample is small, and that is the
#' point: because it is a random sample of the nonrespondents, the outcomes it
#' recovers stand in for the outcomes of every nonrespondent, and the worst-case
#' bounds narrow sharply.
#'
#' The experiment ran a third condition, a placebo group that read nothing on
#' the topic. It is not analyzed in the paper and is not shipped here, so the
#' data are the polarized-versus-moderate contrast the paper reports and nothing
#' else. \code{data-raw/levendusky_replication.R} builds them from the archive.
#'
#' @format A tibble with 1,980 rows and 10 columns:
#' \describe{
#'   \item{X_party_id}{Party identification: \code{Dem}, \code{Ind}, or
#'     \code{Rep}. The poststratification variable used in Table 3.}
#'   \item{Z_condition}{The condition as assigned: \code{Moderate} or
#'     \code{Polarized}.}
#'   \item{Z}{Polarized (1) versus moderate (0). The contrast analyzed
#'     throughout.}
#'   \item{R1}{Responded in the Wave 2 initial sample.}
#'   \item{Attempt}{Selected for the follow-up sample and offered the higher
#'     incentive.}
#'   \item{R2}{Responded to the follow-up attempt.}
#'   \item{Y_polarization_w1}{Perceived polarization at Wave 1, from 0 to 6.}
#'   \item{Y_polarization_w2}{Perceived polarization at Wave 2, from 0 to 6. The
#'     dependent variable throughout, and the one with missing values.}
#'   \item{Y_extremity_w1}{Perceived extremity at Wave 1, from 0 to 3.}
#'   \item{Y_extremity_w2}{Perceived extremity at Wave 2, from 0 to 3.}
#' }
#'
#' Perceived polarization is built from a battery of policy questions. Subjects
#' gave their own view and then guessed how a typical Democratic voter and a
#' typical Republican voter would answer. The outcome is the average absolute
#' difference between the two guesses.
#'
#' The response indicators rather than the missing values define who responded.
#' Sixteen subjects have a Wave 2 outcome recorded despite \code{R1 == 0} and
#' \code{Attempt == 0}, which is why 448 outcomes are \code{NA} where 536 subjects
#' did not respond. They are partial completions: they started the Wave 2 survey
#' and abandoned it, and the pre-analysis plan averages the policy items a subject
#' did answer, so answering even one of the four yields a value for the outcome.
#' Every subject who completed the survey answered all four; ten of these sixteen
#' answered fewer, and their missingness across the rest of the Wave 2
#' questionnaire follows the order the questions were asked. \code{R1} marks
#' completing the survey, and every estimator here keys on \code{R1},
#' \code{Attempt}, and \code{R2}, as the paper does, so those sixteen outcomes go
#' unused.
#'
#' They are shipped rather than dropped, because the paper counts them. Each enters
#' every bound as part of its arm's size and its nonrespondent count, and none enters
#' through its outcome, so the naive difference in means among respondents is
#' identical whether they are kept or dropped while the bounds are not: dropping them
#' moves the first column of Table 3 from (-1.54, 1.71) to (-1.50, 1.68) and narrows
#' every interval in the table. Narrowing an identification region by deleting
#' subjects whose outcomes are unknown narrows it without learning anything, and
#' breaking off partway through a survey is itself a post-treatment behavior, split
#' seven and nine across the two arms here. A researcher who wants to depart from the
#' paper's handling can drop them with
#' \code{subset(levendusky_replication, !(R1 == 0 & Attempt == 0 & !is.na(Y_polarization_w2)))},
#' or count them as respondents, which uses the answers they did give and narrows the
#' first column further, to (-1.49, 1.66).
#'
#' @source Coppock, Alexander, Alan S. Gerber, Donald P. Green, and Holger L.
#'   Kern (2016). Replication Data for: Combining double sampling and bounds to
#'   address non-ignorable missing outcomes in randomized experiments. Harvard
#'   Dataverse. \doi{10.7910/DVN/AQB4MP}, file 2887314
#'   (\code{levendusky_mturk_clean.csv}).
#'
#' @references
#' Coppock, Alexander, Alan S. Gerber, Donald P. Green, and Holger L. Kern (2017).
#' Combining Double Sampling and Bounds to Address Nonignorable Missing Outcomes
#' in Randomized Experiments. \emph{Political Analysis} 25(2):188-206.
#' \doi{10.1017/pan.2016.6}
#'
#' Levendusky, Matthew, and Neil Malhotra (2016). Does Media Coverage of Partisan
#' Polarization Affect Political Attitudes? \emph{Political Communication}
#' 33(2):283-301.
#'
#' @examples
#' # Table 1: attrition by condition
#' with(levendusky_replication, table(Z_condition, R1))
#'
#' # Table 3, column 2
#' estimator_ds(Y_polarization_w2, Z, R1, Attempt, R2,
#'              minY = 0, maxY = 6, data = levendusky_replication)
"levendusky_replication"

#' Simulated double sampling
#'
#' A simulated two-arm experiment for which the sensitivity analysis of
#' Coppock, Gerber, Green, and Kern (2017) has a delta* strictly between 0 and
#' 1. The paper's own application does not have one (see
#' \code{\link{levendusky_replication}} and the package vignette).
#'
#' The design follows the paper's. Half of 2,000 subjects are assigned to
#' treatment. The outcome runs from 0 to 6, and subjects with lower outcomes are
#' less likely to respond to the first attempt, so initial nonresponse is
#' nonignorable. A random sample of 100 initial nonrespondents in each arm is
#' then pursued a second time. Each responds with probability 0.75, regardless of
#' the outcome. The average treatment effect among the 2,000 subjects is 0.385.
#' \code{data-raw/simulated_double_sampling.R} generates the data.
#'
#' @format A tibble with 2,000 rows and 5 columns:
#' \describe{
#'   \item{Z}{Treatment (1) versus control (0).}
#'   \item{R1}{Responded to the first attempt.}
#'   \item{Attempt}{Drawn into the follow-up sample.}
#'   \item{R2}{Responded to the follow-up attempt.}
#'   \item{Y}{The outcome, an integer from 0 to 6, \code{NA} for subjects who
#'     never responded.}
#' }
#'
#' @references
#' Coppock, Alexander, Alan S. Gerber, Donald P. Green, and Holger L. Kern (2017).
#' Combining Double Sampling and Bounds to Address Nonignorable Missing Outcomes
#' in Randomized Experiments. \emph{Political Analysis} 25(2):188-206.
#' \doi{10.1017/pan.2016.6}
#'
#' @examples
#' sensitivity_ds(Y, Z, R1, Attempt, R2, minY = 0, maxY = 6,
#'                data = simulated_double_sampling)
"simulated_double_sampling"
