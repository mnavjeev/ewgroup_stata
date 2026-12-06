*! version 0.3.0 06dec2026
// Validate every output before changing any original variable.
program define _ewgroup_validate_outputs
    version 16.0
    syntax, [OUTPUTS(string) PROTECTED(string) REPLACE]
    local seen
    foreach v of local outputs {
        confirm name `v'
        if substr("`v'", 1, 2) == "__" {
            di as err "{p 0 4 2}output variable `v' uses Stata's reserved temporary-name prefix{p_end}"
            exit 198
        }
        if strpos(" `seen' ", " `v' ") {
            di as err "{p 0 4 2}output variable `v' is requested more than once{p_end}"
            exit 198
        }
        local seen `seen' `v'
        if strpos(" `protected' ", " `v' ") {
            di as err "{p 0 4 2}output variable `v' conflicts with an input variable{p_end}"
            exit 110
        }
        capture confirm variable `v', exact
        if !_rc {
            if "`replace'" == "" {
                di as err "{p 0 4 2}`v' already exists; specify replace to overwrite{p_end}"
                exit 110
            }
            confirm numeric variable `v', exact
        }
        else {
            confirm new variable `v'
        }
    }
    // One temporary double variable is needed for every requested output.
    local nout : word count `outputs'
    if c(k) + `nout' > c(maxvar) {
        di as err "{p 0 4 2}insufficient variable capacity to stage the requested outputs{p_end}"
        di as err "{p 0 4 2}increase maxvar or request fewer generated variables{p_end}"
        exit 900
    }
end
