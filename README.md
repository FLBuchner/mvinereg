# mvinereg

An R package for multivariate fork vine regression.

## How to install

    # install.packages("remotes")
    remotes::install_github("FLBuchner/mvinereg", quiet = TRUE)
    
## Usage
    
    library(mvinereg)
    
    # sample data
    data(data)
    
    # fit vine regression model
    fit <- mvinereg(cbind(U1, U2, U3) ~ U4 + U5 + U6,
                    data = data,
                    family_set = "parametric",
                    selcrit = "bic",
                    uscale = TRUE)
    
    # inspect model
    summary(fit)