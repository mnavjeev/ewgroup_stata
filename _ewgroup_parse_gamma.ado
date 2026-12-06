*! version 0.3.0 06dec2026
// Parse gamma(), factor() and gammagrid() for ewgroup and ewgroup_core.
// Returns r(method) (sure, sure_min, rule or fixed), r(code) (2, 3, 1 or 0,
// as the Mata code expects), and the locals r(value) (the fixed gamma as typed, or "."),
// r(factor) and r(grid). Numbers are passed on as typed to keep full precision.
program define _ewgroup_parse_gamma, rclass
    version 16.0
    syntax, [GAMMA(string) FACTOR(string) GRID(numlist >0)]
    local gamma = strtrim(`"`gamma'"')
    local method sure
    local value .
    if `"`gamma'"' != "" {
        if inlist(lower(`"`gamma'"'), "sure", "sure_min", "rule") {
            local method = lower(`"`gamma'"')
        }
        else {
            capture confirm number `gamma'
            if _rc {
                di as err "{p 0 4 2}gamma() must be sure, sure_min, rule, or a positive number{p_end}"
                exit 198
            }
            if missing(`gamma') | `gamma' <= 0 {
                di as err "{p 0 4 2}gamma() must be sure, sure_min, rule, or a positive number{p_end}"
                exit 198
            }
            local method fixed
            local value `gamma'
        }
    }
    if `"`factor'"' != "" {
        capture confirm number `factor'
        if _rc {
            di as err "{p 0 4 2}factor() must be a positive number{p_end}"
            exit 198
        }
        if missing(`factor') | `factor' <= 0 {
            di as err "{p 0 4 2}factor() must be a positive number{p_end}"
            exit 198
        }
        // factor() on its own asks for the rule of thumb.
        if `"`gamma'"' == "" local method rule
        else if "`method'" != "rule" {
            di as err "{p 0 4 2}factor() may be combined only with gamma(rule){p_end}"
            exit 198
        }
    }
    else local factor 0.2
    if "`grid'" != "" & !inlist("`method'", "sure", "sure_min") {
        di as err "{p 0 4 2}gammagrid() may be combined only with gamma(sure) or gamma(sure_min){p_end}"
        exit 198
    }
    return local method "`method'"
    return local grid "`grid'"
    return local value "`value'"
    return local factor "`factor'"
    local code 0
    if "`method'" == "rule" local code 1
    if "`method'" == "sure" local code 2
    if "`method'" == "sure_min" local code 3
    return scalar code = `code'
end
