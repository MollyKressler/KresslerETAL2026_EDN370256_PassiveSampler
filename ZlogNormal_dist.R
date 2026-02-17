library(nimble)

dZlogNormal <- nimbleFunction(
  run = function(x = double(0), pz = double(0), 
                 meanlog = double(0), sdlog = double(0),
                 log = integer(0, default = 0)) {
    returnType(double(0))
    
    # Guard against invalid values
    if (x < 0) {
      if (log) {
        return(-Inf)
      } else {
        return(0)
      }
    }
    if (sdlog <= 0) {
      if (log) {
        return(-Inf)
      } else {
        return(0)
      }
    }
    
    # Calculate log density for lognormal
    log_density <- dlnorm(x, meanlog, sdlog, log = TRUE)
    
    if (x != 0) {
      # Calculate the probability for non-zero values
      totalProb <- (1 - pz) * exp(log_density)
      if (log) {
        return(log(totalProb))
      } else {
        return(totalProb)
      }
    } else {
      # Calculate the total probability for zero (including zero-inflation)
      zero_prob <- 0  # Lognormal distribution does not assign any probability mass at zero
      totalProbZero <- pz + (1 - pz) * zero_prob
      if (log) {
        return(log(totalProbZero))
      } else {
        return(totalProbZero)
      }
    }
  }
)

# Define the zero-inflated lognormal random generation function
rZlogNormal <- nimbleFunction(
  run = function(n = integer(0), pz = double(0), 
                 meanlog = double(0), sdlog = double(0)) {
    returnType(double(0))
    
    if(n != 1) print("rZlogNormal only allows n = 1; using n = 1.")
    
    if (runif(1) < pz) {
        results <- 0
      } else {
        # Generate from lognormal distribution
        results <- rlnorm(1, meanlog, sdlog)
      }
    return(results)  # Return the vector of generated values
  }
)

# Register the distribution with NIMBLE
registerDistributions(list(
  dZlogNormal = list(
    BUGSdist = "dZlogNormal(pz, meanlog, sdlog)",
    discrete = FALSE,
    pqAvail = FALSE, 
    range = c(0, Inf)
  )
))

