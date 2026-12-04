## Build the sign-prior datasets: real datasets whose predictors have an
## expected sign from economic theory or domain knowledge, so that a sign
## prior (the beta argument of suni2D) is meaningful. Writes
##   data/<family>/<name>.csv  response "target" and numeric predictors
##   sign_priors.csv           dataset, family, variable, sign (+1, -1, 0), basis
##   datasets.csv              one row per dataset (field, source, n, p, ...)
## A sign of 0 means "no prior" (suni2D then uses the univariate slope).
##
## Run locally from the package root, with the data packages available:
##   Rscript inst/sign_prior_data/make_sign_data.R [extra_lib]
## Data packages (CRAN): AER, Ecdat, wooldridge, hdm, ISLR2, mlbench, faraway,
## forecastdom, MASS. The red wine data come from the UCI repository.
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) .libPaths(c(args[1], .libPaths()))
out_dir <- "inst/sign_prior_data"
get_data <- function(name, pkg) {
  e <- new.env()
  utils::data(list = name, package = pkg, envir = e)
  e[[name]]
}
yes <- function(f) as.numeric(f == "yes")

datasets <- list()
## add(): name, family, target vector, predictor data frame, named signs
## (every predictor; 0 = no prior), named bases (one per nonzero sign), and
## metadata.
add <- function(name, family, y, X, signs, basis, field, response, source,
                reference) {
  X <- as.data.frame(X)
  stopifnot(identical(sort(names(signs)), sort(names(X))),
    all(signs %in% c(-1, 0, 1)),
    all(names(signs)[signs != 0] %in% names(basis)),
    make.names(names(X)) == names(X), length(y) == nrow(X))
  dat <- data.frame(target = as.numeric(y), X, check.names = FALSE)
  dat <- dat[stats::complete.cases(dat), , drop = FALSE]
  if (family == "binomial") stopifnot(all(dat$target %in% c(0, 1)))
  pri <- data.frame(dataset = name, family = family, variable = names(X),
    sign = as.integer(signs[names(X)]),
    basis = ifelse(signs[names(X)] != 0, unname(basis[names(X)]), ""))
  datasets[[name]] <<- list(name = name, family = family, data = dat, prior = pri,
    meta = data.frame(name = name, family = family, field = field,
      n = nrow(dat), p = ncol(dat) - 1L, n_pos = sum(signs == 1),
      n_neg = sum(signs == -1), n_zero = sum(signs == 0),
      response = response, source = source, reference = reference))
}

## ======================================================== gaussian
## 1. California school districts (Stock & Watson)
d <- get_data("CASchools", "AER")
add("CASchools", "gaussian", (d$read + d$math) / 2,
  data.frame(str = d$students / d$teachers, expenditure = d$expenditure,
    computer_per_student = d$computer / d$students, income = d$income,
    english = d$english, lunch = d$lunch, calworks = d$calworks,
    log_students = log(d$students), grades_KK08 = as.numeric(d$grades == "KK-08")),
  c(str = -1, expenditure = 1, computer_per_student = 1, income = 1, english = -1,
    lunch = -1, calworks = -1, log_students = 0, grades_KK08 = 0),
  c(str = "smaller classes raise scores (class-size effect)",
    expenditure = "more spending per pupil",
    computer_per_student = "more instructional resources",
    income = "district income (family background)",
    english = "share of English learners lowers average scores",
    lunch = "share eligible for free lunch (poverty)",
    calworks = "share on income assistance (poverty)"),
  "education economics", "average of reading and math test scores, 1998-99",
  "AER::CASchools", "Stock and Watson (2007), Introduction to Econometrics, ch. 4-9")

## 2. Windsor house prices (hedonic)
d <- get_data("HousePrices", "AER")
X <- data.frame(log_lotsize = log(d$lotsize), bedrooms = d$bedrooms,
  bathrooms = d$bathrooms, stories = d$stories, driveway = yes(d$driveway),
  recreation = yes(d$recreation), fullbase = yes(d$fullbase), gasheat = yes(d$gasheat),
  aircon = yes(d$aircon), garage = d$garage, prefer = yes(d$prefer))
add("HousePrices", "gaussian", log(d$price), X,
  setNames(rep(1, ncol(X)), names(X)),
  c(log_lotsize = "larger lot", bedrooms = "more bedrooms", bathrooms = "more bathrooms",
    stories = "more stories", driveway = "has a driveway", recreation = "has a recreation room",
    fullbase = "has a finished basement", gasheat = "gas water heating",
    aircon = "central air conditioning", garage = "more garage places",
    prefer = "preferred neighbourhood"),
  "real estate (hedonic pricing)", "log sale price, Windsor (Canada) 1987",
  "AER::HousePrices", "Anglin and Gencay (1996), J. Applied Econometrics 11, 633-648")

## 3. Cigarette demand, US states 1963-92
d <- get_data("Cigar", "Ecdat")
add("Cigar", "gaussian", log(d$sales),
  data.frame(log_real_price = log(d$price / d$cpi), log_real_pimin = log(d$pimin / d$cpi),
    log_real_ndi = log(d$ndi / d$cpi), pop16_share = d$pop16 / d$pop,
    log_pop = log(d$pop), year = d$year),
  c(log_real_price = -1, log_real_pimin = 1, log_real_ndi = 0, pop16_share = 0,
    log_pop = 0, year = -1),
  c(log_real_price = "law of demand (own price)",
    log_real_pimin = "cheaper cigarettes in a neighbouring state lower home sales (bootlegging)",
    year = "secular decline in smoking after the health warnings of the 1960s"),
  "health economics (cigarette demand)", "log packs sold per person aged 14+",
  "Ecdat::Cigar", "Baltagi and Levin (1992), Structural Change and Economic Dynamics 3, 321-335; Baltagi, Griffin and Xiong (2000), Rev. Econ. Stat. 82, 117-126")

## 4. Current Population Survey 1985 (wages)
d <- get_data("CPS1985", "AER")
## age is dropped: experience = age - education - 6, an exact linear relation
add("CPS1985", "gaussian", log(d$wage),
  data.frame(education = d$education, experience = d$experience,
    hispanic = as.numeric(d$ethnicity == "hispanic"),
    other_ethnicity = as.numeric(d$ethnicity == "other"),
    nonsouth = as.numeric(d$region == "other"), female = as.numeric(d$gender == "female"),
    union = yes(d$union), married = yes(d$married),
    occ_technical = as.numeric(d$occupation == "technical"),
    occ_services = as.numeric(d$occupation == "services"),
    occ_office = as.numeric(d$occupation == "office"),
    occ_sales = as.numeric(d$occupation == "sales"),
    occ_management = as.numeric(d$occupation == "management"),
    sector_construction = as.numeric(d$sector == "construction"),
    sector_other = as.numeric(d$sector == "other")),
  c(education = 1, experience = 1, hispanic = -1, other_ethnicity = -1, nonsouth = 1,
    female = -1, union = 1, married = 1, occ_technical = 0, occ_services = 0,
    occ_office = 0, occ_sales = 0, occ_management = 0, sector_construction = 0,
    sector_other = 0),
  c(education = "return to schooling", experience = "return to experience",
    hispanic = "documented ethnic wage gap", other_ethnicity = "documented ethnic wage gap",
    nonsouth = "southern wage discount", female = "documented gender wage gap",
    union = "union wage premium", married = "marriage wage premium"),
  "labor economics", "log hourly wage, May 1985",
  "AER::CPS1985", "Berndt (1991), The Practice of Econometrics, ch. 5")

## 5. Boston housing, corrected (hedonic / environmental)
d <- get_data("BostonHousing2", "mlbench")
## b (a transform of the Black population share) is dropped; town, tract,
## lon, lat and the uncorrected medv are not predictors
add("BostonHousing2", "gaussian", log(d$cmedv),
  data.frame(crim = d$crim, zn = d$zn, indus = d$indus,
    chas = as.numeric(as.character(d$chas)), nox = d$nox, rm = d$rm, age = d$age,
    dis = d$dis, rad = d$rad, tax = d$tax, ptratio = d$ptratio, lstat = d$lstat),
  c(crim = -1, zn = 1, indus = 0, chas = 1, nox = -1, rm = 1, age = 0, dis = -1,
    rad = 1, tax = -1, ptratio = -1, lstat = -1),
  c(crim = "crime rate", zn = "large-lot residential zoning (low density)",
    chas = "Charles river frontage (amenity)", nox = "air pollution",
    rm = "more rooms", dis = "farther from employment centres",
    rad = "highway accessibility", tax = "property tax rate",
    ptratio = "pupil-teacher ratio (school quality)", lstat = "share of lower-status population"),
  "real estate / environmental economics", "log median home value (corrected), 1970 census tracts",
  "mlbench::BostonHousing2", "Harrison and Rubinfeld (1978), J. Environ. Econ. Manag. 5, 81-102; corrected values: Gilley and Pace (1996)")

## 6. Personal computer prices 1993-95 (hedonic)
d <- get_data("Computers", "Ecdat")
add("Computers", "gaussian", log(d$price),
  data.frame(speed = d$speed, log_hd = log(d$hd), log_ram = log(d$ram), screen = d$screen,
    cd = yes(d$cd), multi = yes(d$multi), premium = yes(d$premium), ads = d$ads,
    trend = d$trend),
  ## premium (IBM or COMPAQ) was first given +1 (brand premium) but set to 0
  ## after the data check of prepare_sign_data.R: its univariate and full-data
  ## slopes are both strongly negative (t = -42), so the brand effect in these
  ## data is not the textbook premium
  c(speed = 1, log_hd = 1, log_ram = 1, screen = 1, cd = 1, multi = 1, premium = 0,
    ads = 0, trend = -1),
  c(speed = "faster processor", log_hd = "larger hard drive", log_ram = "more memory",
    screen = "larger screen", cd = "has a CD-ROM", multi = "multimedia kit",
    trend = "quality-adjusted PC prices fall over time"),
  "industrial organization (hedonic prices)", "log price of a 486 PC, US 1993-95",
  "Ecdat::Computers", "Stengos and Zacharias (2006), J. Applied Econometrics 21, 371-386")

## 7. CEO salaries (corporate finance)
d <- get_data("ceosal2", "wooldridge")
add("ceosal2", "gaussian", d$lsalary,
  data.frame(lsales = d$lsales, lmktval = d$lmktval, profits = d$profits,
    ceoten = d$ceoten, comten = d$comten, age = d$age, college = d$college, grad = d$grad),
  c(lsales = 1, lmktval = 1, profits = 1, ceoten = 1, comten = 0, age = 0, college = 0,
    grad = 0),
  c(lsales = "firm size", lmktval = "firm market value (performance)",
    profits = "firm profits (performance)", ceoten = "tenure as CEO"),
  "corporate finance (executive pay)", "log CEO salary, 1990",
  "wooldridge::ceosal2", "Wooldridge (2020), Introductory Econometrics, 7th ed., data set CEOSAL2 (Business Week, 1990)")

## 8. 401(k) eligibility and household wealth (household finance)
d <- get_data("pension", "hdm")
add("pension401k", "gaussian", d$net_tfa / 1000,
  data.frame(e401 = d$e401, inc = d$inc / 1000, age = d$age, educ = d$educ,
    fsize = d$fsize, marr = d$marr, twoearn = d$twoearn, db = d$db, pira = d$pira,
    hown = d$hown, male = d$male),
  c(e401 = 1, inc = 1, age = 1, educ = 1, fsize = 0, marr = 0, twoearn = 0, db = 0,
    pira = 1, hown = 1, male = 0),
  c(e401 = "401(k) eligibility raises saving", inc = "income",
    age = "life-cycle accumulation", educ = "education",
    pira = "IRA participation (saver type)", hown = "home ownership"),
  "household finance", "net financial assets ($1000), SIPP 1991",
  "hdm::pension", "Poterba, Venti and Wise (1995), J. Public Econ. 58, 1-32; Chernozhukov and Hansen (2004), Rev. Econ. Stat. 86, 735-751")

## 9. Cigarette smoking (health economics)
d <- get_data("smoke", "wooldridge")
add("smoke", "gaussian", d$cigs,
  data.frame(lcigpric = d$lcigpric, lincome = d$lincome, educ = d$educ, age = d$age,
    agesq = d$agesq, restaurn = d$restaurn, white = d$white),
  c(lcigpric = -1, lincome = 0, educ = -1, age = 1, agesq = -1, restaurn = -1, white = 0),
  c(lcigpric = "law of demand", educ = "education lowers smoking",
    age = "smoking rises with age at first (life cycle)",
    agesq = "and falls later (concave life cycle)",
    restaurn = "restaurant smoking restrictions"),
  "health economics", "cigarettes smoked per day",
  "wooldridge::smoke", "Mullahy (1997), Rev. Econ. Stat. 79, 586-593; Wooldridge (2020), Example 8.7")

## 10. Birth weight (health economics)
d <- get_data("bwght", "wooldridge")
add("bwght", "gaussian", d$bwght,
  data.frame(cigs = d$cigs, lfaminc = d$lfaminc, parity = d$parity, male = d$male,
    white = d$white, motheduc = d$motheduc, fatheduc = d$fatheduc, cigprice = d$cigprice),
  c(cigs = -1, lfaminc = 1, parity = 1, male = 1, white = 1, motheduc = 0, fatheduc = 0,
    cigprice = 0),
  c(cigs = "maternal smoking lowers birth weight", lfaminc = "family income",
    parity = "later births are heavier", male = "boys are heavier",
    white = "documented racial gap in US birth weight"),
  "health economics", "birth weight (ounces)",
  "wooldridge::bwght", "Mullahy (1997), Rev. Econ. Stat. 79, 586-593; Wooldridge (2020), data set BWGHT")

## 11. Auto MPG
d <- get_data("Auto", "ISLR2")
add("Auto", "gaussian", d$mpg,
  data.frame(cylinders = d$cylinders, displacement = d$displacement,
    horsepower = d$horsepower, weight = d$weight, acceleration = d$acceleration,
    year = d$year, origin_europe = as.numeric(d$origin == 2),
    origin_japan = as.numeric(d$origin == 3)),
  c(cylinders = -1, displacement = -1, horsepower = -1, weight = -1, acceleration = 0,
    year = 1, origin_europe = 0, origin_japan = 0),
  c(cylinders = "larger engines burn more fuel", displacement = "larger engines burn more fuel",
    horsepower = "more power burns more fuel", weight = "heavier cars burn more fuel",
    year = "fuel-economy technology improved over 1970-82"),
  "automotive engineering", "miles per gallon",
  "ISLR2::Auto", "Quinlan (1993); James, Witten, Hastie and Tibshirani (2021), ISLR 2nd ed.")

## 12. Economics journal subscriptions
d <- get_data("Journals", "AER")
add("Journals", "gaussian", log(d$subs),
  data.frame(log_price = log(d$price), log_citations = log(d$citations),
    log_age = log(2000 - d$foundingyear), log_characters = log(d$charpp * d$pages / 1e6),
    society = yes(d$society)),
  c(log_price = -1, log_citations = 1, log_age = 1, log_characters = 1, society = 0),
  c(log_price = "law of demand (library subscriptions)", log_citations = "journal quality",
    log_age = "established journals have more subscribers", log_characters = "more content per year"),
  "economics of publishing (demand)", "log number of library subscriptions, 2000",
  "AER::Journals", "Bergstrom (2001), J. Econ. Perspectives 15(4), 183-198; Stock and Watson (2007), ch. 8")

## 13. Cross-country growth (Barro-Lee)
d <- get_data("GrowthData", "hdm")
X <- d[, setdiff(names(d), c("Outcome", "intercept"))]
s <- setNames(rep(0, ncol(X)), names(X))
gb <- c(
  gdpsh465 = "conditional convergence: poorer countries grow faster",
  bmp1l = "black-market premium (distortions)", freeop = "trade openness",
  freetar = "tariff restrictions", invsh41 = "investment share",
  gvxdxe41 = "non-productive government consumption", govsh41 = "government consumption share",
  govwb1 = "government consumption share", pinstab1 = "political instability",
  lifee065 = "life expectancy (health)", fert65 = "fertility", fert1 = "fertility",
  mort65 = "infant mortality", mort1 = "infant mortality", gpop1 = "population growth (capital dilution)",
  p65 = "primary enrolment", s65 = "secondary enrolment", h65 = "higher-education enrolment",
  human65 = "average years of schooling", syr65 = "average years of secondary schooling",
  hyr65 = "average years of higher schooling", sec65 = "secondary schooling attained",
  secc65 = "secondary schooling completed", high65 = "higher schooling attained",
  highc65 = "higher schooling completed", no65 = "share with no schooling",
  teapri65 = "pupil-teacher ratio, primary (school quality)",
  teasec65 = "pupil-teacher ratio, secondary (school quality)", tot1 = "terms-of-trade growth")
neg <- c("gdpsh465", "bmp1l", "freetar", "gvxdxe41", "govsh41", "govwb1", "pinstab1",
  "fert65", "fert1", "mort65", "mort1", "gpop1", "no65", "teapri65", "teasec65")
s[setdiff(names(gb), neg)] <- 1
s[neg] <- -1
stopifnot(all(names(gb) %in% names(X)))
add("GrowthData", "gaussian", d$Outcome, X, s, gb,
  "macroeconomics (growth)", "growth of GDP per capita, 1965-75 and 1975-85",
  "hdm::GrowthData", "Barro and Lee (1994), Carnegie-Rochester Conf. Ser. 40, 1-46; Barro (1991), QJE 106, 407-443; Belloni, Chernozhukov and Hansen (2014), Rev. Econ. Stud. 81, 608-650")

## 14. Prostate cancer
d <- get_data("prostate", "faraway")
X <- d[, c("lcavol", "lweight", "age", "lbph", "svi", "lcp", "gleason", "pgg45")]
add("prostate", "gaussian", d$lpsa, X, setNames(rep(1, 8), names(X)),
  c(lcavol = "tumour volume", lweight = "prostate weight", age = "PSA rises with age",
    lbph = "benign prostatic hyperplasia raises PSA", svi = "seminal vesicle invasion",
    lcp = "capsular penetration", gleason = "tumour grade", pgg45 = "share of high-grade tumour"),
  "medicine", "log prostate-specific antigen",
  "faraway::prostate", "Stamey et al. (1989), J. Urology 141, 1076-1083; Hastie, Tibshirani and Friedman (2009), ESL ch. 3")

## 15. Red wine quality
wine_file <- file.path(tempdir(), "winequality-red.csv")
utils::download.file(
  "https://archive.ics.uci.edu/ml/machine-learning-databases/wine-quality/winequality-red.csv",
  wine_file, mode = "wb", quiet = TRUE)
d <- utils::read.csv(wine_file, sep = ";")
names(d) <- gsub("[.]", "_", names(d))
X <- d[, setdiff(names(d), "quality")]
add("winequality_red", "gaussian", d$quality, X,
  c(fixed_acidity = 0, volatile_acidity = -1, citric_acid = 1, residual_sugar = 0,
    chlorides = -1, free_sulfur_dioxide = 0, total_sulfur_dioxide = -1, density = 0,
    pH = 0, sulphates = 1, alcohol = 1),
  c(volatile_acidity = "acetic acid gives a vinegar taste", citric_acid = "freshness",
    chlorides = "saltiness", total_sulfur_dioxide = "noticeable SO2 in nose and taste",
    sulphates = "antimicrobial and antioxidant", alcohol = "body and aroma"),
  "food science", "median sensory quality score (0-10)",
  "UCI wine-quality (red)", "Cortez, Cerdeira, Almeida, Matos and Reis (2009), Decision Support Systems 47, 547-553")

## 16-17. Equity premium (Goyal-Welch predictors; technical indicators)
## The response is next month's log equity premium; predictors are known at
## the end of the current month. DE = DP - EP and TMS = LTY - TBL exactly, so
## DE and TMS are dropped; with TMS dropped the LTY coefficient is the sum of
## the level and term-spread effects, whose signs differ, so LTY gets no prior.
rz <- get_data("rz2013", "forecastdom")
stopifnot(max(abs(rz$DE - (rz$DP - rz$EP))) < 1e-8, max(abs(rz$TMS - (rz$LTY - rz$TBL))) < 1e-8)
macro <- c("DP", "DY", "EP", "SVAR", "BM", "NTIS", "TBL", "LTY", "LTR", "DFY", "DFR", "INFL_lag")
msign <- c(DP = 1, DY = 1, EP = 1, SVAR = 1, BM = 1, NTIS = -1, TBL = -1, LTY = 0, LTR = 1,
  DFY = 1, DFR = 1, INFL_lag = -1)
mbasis <- c(DP = "high valuation ratio predicts high returns", DY = "high valuation ratio predicts high returns",
  EP = "high valuation ratio predicts high returns", SVAR = "risk-return trade-off",
  BM = "high valuation ratio predicts high returns", NTIS = "equity issuance precedes low returns",
  TBL = "high short rates predict low returns", LTR = "bond-return momentum / business-cycle risk",
  DFY = "default spread: higher risk premium", DFR = "default return spread: higher risk premium",
  INFL_lag = "inflation predicts low real returns")
nr <- length(rz$eq_prem)
X <- rz[-nr, macro]
add("equity_premium_macro", "gaussian", rz$eq_prem[-1], X, msign, mbasis,
  "finance (asset pricing)", "next month's log equity premium (S&P 500), 1927-2010",
  "forecastdom::rz2013", "Goyal and Welch (2008), Rev. Financ. Stud. 21, 1455-1508; Campbell and Thompson (2008), Rev. Financ. Stud. 21, 1509-1531; Rapach and Zhou (2013), Handbook of Economic Forecasting 2A")
tk <- get_data("nrtz2014", "forecastdom")
tech <- setdiff(names(tk), c("date", "eq_prem"))
m <- merge(rz[, c("date", "eq_prem", macro)], tk[, c("date", tech)], by = "date")
m <- m[order(m$date), ]
stopifnot(all(diff(as.numeric(format(m$date, "%Y")) * 12 + as.numeric(format(m$date, "%m"))) == 1))
X <- m[-nrow(m), c(macro, tech)]
add("equity_premium_macro_tech", "gaussian", m$eq_prem[-1], X,
  c(msign, setNames(rep(1, length(tech)), tech)),
  c(mbasis, setNames(rep("technical buy signal (moving-average, momentum or volume rule)", length(tech)), tech)),
  "finance (asset pricing)", "next month's log equity premium, 1951-2010",
  "forecastdom::rz2013 + forecastdom::nrtz2014", "Neely, Rapach, Tu and Zhou (2014), Management Science 60, 1772-1791; Goyal and Welch (2008)")

## ======================================================== binomial
## B1. Boston HMDA mortgage denials
d <- get_data("HMDA", "AER")
add("HMDA", "binomial", yes(d$deny),
  data.frame(pirat = d$pirat, hirat = d$hirat, lvrat = d$lvrat,
    chist = as.numeric(as.character(d$chist)), mhist = as.numeric(as.character(d$mhist)),
    phist = yes(d$phist), unemp = d$unemp, selfemp = yes(d$selfemp),
    insurance = yes(d$insurance), condomin = yes(d$condomin), afam = yes(d$afam),
    single = yes(d$single), hschool = yes(d$hschool)),
  c(pirat = 1, hirat = 1, lvrat = 1, chist = 1, mhist = 1, phist = 1, unemp = 1,
    selfemp = 1, insurance = 1, condomin = 0, afam = 0, single = 0, hschool = -1),
  c(pirat = "payment-to-income ratio", hirat = "housing-expense-to-income ratio",
    lvrat = "loan-to-value ratio", chist = "worse consumer credit history",
    mhist = "worse mortgage credit history", phist = "public bad-credit record",
    unemp = "industry unemployment rate (income risk)", selfemp = "self-employed (income risk)",
    insurance = "denied mortgage insurance", hschool = "high-school diploma"),
  "finance (mortgage lending)", "mortgage application denied",
  "AER::HMDA", "Munnell, Tootell, Browne and McEneaney (1996), AER 86, 25-53; Stock and Watson (2007), ch. 11")

## B2. Swiss female labour force participation
d <- get_data("SwissLabor", "AER")
add("SwissLabor", "binomial", yes(d$participation),
  data.frame(income = d$income, age = d$age, age_sq = d$age^2, education = d$education,
    youngkids = d$youngkids, oldkids = d$oldkids, foreign = yes(d$foreign)),
  c(income = -1, age = 1, age_sq = -1, education = 1, youngkids = -1, oldkids = -1,
    foreign = 1),
  c(income = "non-labour income (income effect)", age = "participation rises with age at first",
    age_sq = "and falls later (concave)", education = "higher market wage",
    youngkids = "young children at home", oldkids = "older children at home",
    foreign = "permanent foreign residents participate more"),
  "labor economics", "woman participates in the labour force, Switzerland 1981",
  "AER::SwissLabor", "Gerfin (1996), J. Applied Econometrics 11, 321-339")

## B3. Mroz female labour force participation
d <- get_data("mroz", "wooldridge")
add("mroz", "binomial", d$inlf,
  data.frame(nwifeinc = d$nwifeinc, educ = d$educ, exper = d$exper, expersq = d$expersq,
    age = d$age, kidslt6 = d$kidslt6, kidsge6 = d$kidsge6, huseduc = d$huseduc,
    husage = d$husage, motheduc = d$motheduc, fatheduc = d$fatheduc, unem = d$unem,
    city = d$city),
  c(nwifeinc = -1, educ = 1, exper = 1, expersq = -1, age = -1, kidslt6 = -1, kidsge6 = 0,
    huseduc = 0, husage = 0, motheduc = 0, fatheduc = 0, unem = 0, city = 0),
  c(nwifeinc = "other family income (income effect)", educ = "higher market wage",
    exper = "labour-market attachment", expersq = "concave in experience", age = "older women participate less",
    kidslt6 = "young children at home"),
  "labor economics", "married woman in the labour force, PSID 1975",
  "wooldridge::mroz", "Mroz (1987), Econometrica 55, 765-799; Wooldridge (2020), Example 17.1")

## B4. Credit card applications (expenditure and share are dropped: they are
## observed only after approval)
d <- get_data("CreditCard", "AER")
add("CreditCard", "binomial", yes(d$card),
  data.frame(reports = d$reports, income = d$income, age = d$age, owner = yes(d$owner),
    selfemp = yes(d$selfemp), dependents = d$dependents, months = d$months,
    majorcards = d$majorcards, active = d$active),
  c(reports = -1, income = 1, age = 0, owner = 1, selfemp = -1, dependents = -1, months = 0,
    majorcards = 1, active = 0),
  c(reports = "major derogatory reports", income = "income", owner = "home owner (collateral, stability)",
    selfemp = "self-employed (income risk)", dependents = "more dependents (burden)",
    majorcards = "already holds major credit cards"),
  "consumer finance (credit)", "credit card application accepted",
  "AER::CreditCard", "Greene (1992), A statistical model for credit scoring, NYU Stern working paper; Greene (2003), Econometric Analysis, 5th ed.")

## B5. Pima Indian diabetes
d <- rbind(MASS::Pima.tr, MASS::Pima.te)
X <- d[, c("npreg", "glu", "bp", "skin", "bmi", "ped", "age")]
add("Pima", "binomial", as.numeric(d$type == "Yes"), X, setNames(rep(1, 7), names(X)),
  c(npreg = "number of pregnancies", glu = "plasma glucose", bp = "blood pressure",
    skin = "skinfold thickness (adiposity)", bmi = "body mass index",
    ped = "diabetes pedigree (family history)", age = "age"),
  "medicine", "diabetes (WHO criteria)",
  "MASS::Pima.tr + MASS::Pima.te", "Smith et al. (1988), Proc. Symp. Comput. Appl. Med. Care, 261-265")

## ======================================================== write
for (fam in c("gaussian", "binomial"))
  dir.create(file.path(out_dir, "data", fam), recursive = TRUE, showWarnings = FALSE)
for (ds in datasets) {
  utils::write.csv(ds$data, file.path(out_dir, "data", ds$family, paste0(ds$name, ".csv")),
    row.names = FALSE)
}
pri <- do.call(rbind, lapply(datasets, `[[`, "prior"))
meta <- do.call(rbind, lapply(datasets, `[[`, "meta"))
pkgs <- c("AER", "Ecdat", "wooldridge", "hdm", "ISLR2", "mlbench", "faraway", "forecastdom", "MASS")
meta$package_version <- vapply(sub("::.*", "", meta$source), function(s) {
  s <- strsplit(s, " ")[[1]][1]
  if (s %in% pkgs) as.character(utils::packageVersion(s)) else "download"
}, "")
rownames(pri) <- rownames(meta) <- NULL
utils::write.csv(pri, file.path(out_dir, "sign_priors.csv"), row.names = FALSE)
utils::write.csv(meta, file.path(out_dir, "datasets.csv"), row.names = FALSE)
print(meta[, c("name", "family", "n", "p", "n_pos", "n_neg", "n_zero")])
