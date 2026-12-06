*! version 0.3.0 06dec2026
// Summary estimates plus uncertainty, or raw observations plus group().
program define ewgroup, eclass
    version 16.0
    // Typed without arguments, redisplay the last results.
    if replay() {
        if `"`0'"' != "" {
            di as err "{p 0 4 2}varlist required{p_end}"
            exit 100
        }
        if "`e(cmd)'" != "ewgroup" error 301
        _ewgroup_display
        exit
    }
    // Keep both data and prior estimation results intact on errors or Break.
    tempname previous
    _estimates hold `previous', restore nullok copy
    preserve
    _ewgroup_work `0'
    nobreak {
        _estimates unhold `previous', not
        restore, not
    }
end

program define _ewgroup_work, eclass
    version 16.0
    syntax varlist(numeric min=1) [if] [in], ///
        [GROUP(varname) SIGma(varlist numeric min=1) SE(varname numeric) ///
        VARiance(varname numeric) NOCONstant SIGMA2(string) GAMMA(string) ///
        FACTOR(string) GAMMAGRID(numlist >0) GENerate(name) PREFix(name) TILDEPrefix(name) ///
        WEIGHTSPrefix(name) RETURNWeights NOMATRices REPLACE]

    local covmodes = ("`sigma'" != "") + ("`se'" != "") + ("`variance'" != "")
    if ("`group'" != "" & `covmodes' != 0) | ("`group'" == "" & `covmodes' != 1) {
        di as err "{p 0 4 2}specify group() for raw data, or exactly one of se(), variance(), sigma() for estimates{p_end}"
        exit 198
    }
    if "`group'" == "" & "`noconstant'" != "" {
        di as err "{p 0 4 2}noconstant is allowed only with group(){p_end}"
        exit 198
    }
    if "`group'" != "" & "`weightsprefix'`returnweights'" != "" {
        di as err "{p 0 4 2}weightsprefix() and returnweights are not allowed with group(){p_end}"
        exit 198
    }
    if "`sigma2'" != "" {
        capture confirm number `sigma2'
        if _rc {
            di as err "{p 0 4 2}sigma2() must be finite and positive{p_end}"
            exit 198
        }
        if missing(`sigma2') | `sigma2' <= 0 {
            di as err "{p 0 4 2}sigma2() must be finite and positive{p_end}"
            exit 198
        }
    }
    // An empty numlist option would be rejected, so pass grid() only when given.
    local gridopt
    if "`gammagrid'" != "" local gridopt grid(`gammagrid')
    _ewgroup_parse_gamma, gamma(`gamma') factor(`factor') `gridopt'
    local gamma_method `r(method)'
    local gamma_code = r(code)
    local gamma_value `r(value)'
    local factor_value `r(factor)'
    local gamma_grid `r(grid)'

    marksample touse
    tempname Theta Beta Tilde Cells Ncell Deriv Weights Path
    tempname alpha alpha_u gamma_used sigma2_used sure_A sure_D max_lambda Jcells
    tempname risk_ratio
    local depvar
    local xvars

    if "`group'" == "" {
        local mode summary
        markout `touse' `sigma' `se' `variance'
        quietly count if `touse'
        local N = r(N)
        if `N' == 0 error 2000
        local d : word count `varlist'
        local coefnames `varlist'
        local options `replace' `returnweights' `nomatrices'
        foreach opt in sigma se variance sigma2 gamma factor gammagrid generate prefix tildeprefix weightsprefix {
            if "``opt''" != "" local options `options' `opt'(``opt'')
        }
        quietly ewgroup_core `varlist' if `touse', `options'
        scalar `alpha' = r(alpha)
        scalar `alpha_u' = r(alpha_unconstrained)
        scalar `gamma_used' = r(gamma)
        scalar `sigma2_used' = r(sigma2)
        scalar `sure_A' = r(sure_A)
        scalar `sure_D' = r(sure_D)
        scalar `max_lambda' = r(max_lambda)
        scalar `Jcells' = r(J)
        scalar `risk_ratio' = r(risk_ratio)
        if inlist("`gamma_method'", "sure", "sure_min") matrix `Path' = r(sure_path)
        if "`nomatrices'" == "" {
            matrix `Theta' = r(theta)
            matrix `Tilde' = r(tilde)
            matrix `Deriv' = r(derivative_trace)
            if "`returnweights'" != "" matrix `Weights' = r(weights)
            mata: st_matrix("`Beta'", st_data(selectindex(st_data(., "`touse'")), tokens("`varlist'")))
            mata: st_matrix("`Cells'", selectindex(st_data(., "`touse'")))
            mata: st_matrix("`Ncell'", J(`N', 1, 1))
        }
    }
    else {
        local mode raw
        gettoken depvar xvars : varlist
        // Unquoted, the assignment drops the leading blank gettoken leaves.
        local xvars `xvars'
        capture confirm numeric variable `group'
        if !_rc {
            markout `touse' `group'
            local group_use `group'
        }
        else {
            quietly replace `touse' = 0 if `group' == ""
            tempvar group_num
            quietly egen long `group_num' = group(`group') if `touse'
            // The value label only names cells in error messages, and value
            // labels hold at most 65,536 values.
            quietly summarize `group_num', meanonly
            if r(max) <= 65536 {
                drop `group_num'
                quietly egen long `group_num' = group(`group') if `touse', label
                local group_label `group_num'
            }
            local group_use `group_num'
        }
        quietly count if `touse'
        local N = r(N)
        if `N' == 0 error 2000
        if "`xvars'" == "" & "`noconstant'" != "" {
            di as err "{p 0 4 2}noconstant is not allowed when no covariates are specified{p_end}"
            exit 198
        }
        local d : word count `xvars'
        local coefnames `xvars'
        if "`noconstant'" == "" {
            local ++d
            local coefnames `coefnames' _cons
        }
        if "`sigma2'" == "" local sigma2 -1
        if "`generate'" != "" & "`prefix'" != "" {
            di as err "{p 0 4 2}only one of generate() and prefix() may be specified{p_end}"
            exit 198
        }
        if "`generate'" != "" & `d' > 1 {
            di as err "{p 0 4 2}generate() requires scalar estimates; use prefix() for vectors{p_end}"
            exit 198
        }
        if "`nomatrices'" != "" & "`generate'`prefix'" == "" {
            di as err "{p 0 4 2}nomatrices requires generate() or prefix() for the estimates{p_end}"
            exit 198
        }

        local theta_vars `generate'
        if "`prefix'" != "" {
            forvalues k = 1/`d' {
                local theta_vars `theta_vars' `prefix'`k'
            }
        }
        local tilde_vars
        if "`tildeprefix'" != "" {
            forvalues k = 1/`d' {
                local tilde_vars `tilde_vars' `tildeprefix'`k'
            }
        }
        // Count groups once for a useful preflight matrix-size error.
        tempvar tag
        quietly egen byte `tag' = tag(`group_use') if `touse'
        quietly count if `tag' & `touse'
        scalar `Jcells' = r(N)
        if "`nomatrices'" == "" & max(`Jcells', `d') > c(max_matdim) {
            di as err "{p 0 4 2}returned matrices exceed this Stata edition's matrix limit; use nomatrices{p_end}"
            exit 908
        }
        local all_output `theta_vars' `tilde_vars'
        _ewgroup_validate_outputs, outputs("`all_output'") protected("`varlist' `group'") `replace'
        local theta_stage
        local tilde_stage
        foreach kind in theta tilde {
            foreach v of local `kind'_vars {
                tempvar stage
                quietly generate double `stage' = .
                local `kind'_stage ``kind'_stage' `stage'
            }
        }
        local all_stage `theta_stage' `tilde_stage'
        capture mata: assert(_ewgroup_version() == 300)
        if _rc {
            quietly findfile ewgroup_mata.mata
            quietly do "`r(fn)'"
        }
        local theta_mat
        local beta_mat
        local tilde_mat
        local cells_mat
        local ncell_mat
        local deriv_mat
        if "`nomatrices'" == "" {
            local theta_mat `Theta'
            local beta_mat `Beta'
            local tilde_mat `Tilde'
            local cells_mat `Cells'
            local ncell_mat `Ncell'
            local deriv_mat `Deriv'
        }
        local nocons = ("`noconstant'" != "")
        local path_mat
        if inlist("`gamma_method'", "sure", "sure_min") local path_mat `Path'
        mata: _ewgroup_raw_stata("`depvar'", "`xvars'", "`group_use'", ///
            "`touse'", `nocons', `sigma2', `gamma_code', `gamma_value', ///
            `factor_value', "`gamma_grid'", ///
            "`theta_stage'", "`tilde_stage'", "`theta_mat'", "`beta_mat'", "`tilde_mat'", ///
            "`cells_mat'", "`ncell_mat'", "`deriv_mat'", "`alpha'", "`alpha_u'", ///
            "`gamma_used'", "`sigma2_used'", "`sure_A'", "`sure_D'", ///
            "`max_lambda'", "`Jcells'", "`risk_ratio'", "`path_mat'")
        if "`group_label'" != "" capture label drop `group_label'

        local k 0
        foreach v of local all_output {
            local ++k
            local stage : word `k' of `all_stage'
            capture confirm variable `v', exact
            if !_rc {
                quietly recast double `v'
                quietly replace `v' = `stage' if `touse'
            }
            else {
                quietly rename `stage' `v'
            }
        }
    }

    if "`nomatrices'" == "" {
        matrix colnames `Theta' = `coefnames'
        matrix colnames `Beta' = `coefnames'
        matrix colnames `Tilde' = `coefnames'
        matrix colnames `Deriv' = derivative_trace
        matrix colnames `Cells' = cell
        matrix colnames `Ncell' = N
    }
    ereturn post, esample(`touse') obs(`N')
    ereturn scalar J = `Jcells'
    ereturn scalar d = `d'
    ereturn scalar alpha = `alpha'
    ereturn scalar alpha_unconstrained = `alpha_u'
    ereturn scalar gamma = `gamma_used'
    ereturn scalar sigma2 = `sigma2_used'
    if "`gamma_method'" == "rule" ereturn scalar factor = `factor_value'
    ereturn scalar risk_ratio = `risk_ratio'
    ereturn scalar sure_A = `sure_A'
    ereturn scalar sure_D = `sure_D'
    ereturn scalar max_lambda = `max_lambda'
    if "`nomatrices'" == "" {
        ereturn matrix theta = `Theta'
        ereturn matrix beta_hat = `Beta'
        ereturn matrix tilde = `Tilde'
        ereturn matrix cells = `Cells'
        ereturn matrix ncell = `Ncell'
        ereturn matrix derivative_trace = `Deriv'
        if "`returnweights'" != "" ereturn matrix weights = `Weights'
    }
    if inlist("`gamma_method'", "sure", "sure_min") {
        matrix colnames `Path' = gamma alpha risk_ratio se_diff
        ereturn matrix sure_path = `Path'
    }
    ereturn local cmd "ewgroup"
    ereturn local cmdline `"ewgroup `0'"'
    ereturn local mode "`mode'"
    ereturn local depvar "`depvar'"
    ereturn local xvars "`xvars'"
    ereturn local group "`group'"
    ereturn local coefnames "`coefnames'"
    ereturn local noconstant "`noconstant'"
    ereturn local nomatrices "`nomatrices'"
    ereturn local gamma_method "`gamma_method'"

    _ewgroup_display
end

program define _ewgroup_display
    version 16.0
    if "`e(gamma_method)'" == "sure" local gamma_text "chosen by SURE, one-SE rule"
    else if "`e(gamma_method)'" == "sure_min" local gamma_text "chosen by SURE"
    else if "`e(gamma_method)'" == "rule" local gamma_text "rule of thumb"
    else local gamma_text "user supplied"
    if "`e(mode)'" == "summary" local data_text "cell estimates"
    else local data_text "raw observations"
    di
    di as text "Adaptive grouped-heterogeneity estimator" ///
        _col(51) "Number of obs" _col(67) "= " as result %10.0fc e(N)
    di as text "Data: `data_text'" ///
        _col(51) "Number of cells" _col(67) "= " as result %10.0fc e(J)
    di as text _col(51) "Coefficients" _col(67) "= " as result %10.0fc e(d)
    di
    di as text "  gamma      = " as result %10.0g e(gamma) ///
        as text "  (`gamma_text')"
    di as text "  alpha      = " as result %10.4f e(alpha) ///
        as text "  (weight on the pooled estimates)"
    if !missing(e(risk_ratio)) {
        di as text "  risk ratio = " as result %10.4f e(risk_ratio) ///
            as text "  (estimated MSE relative to cell-by-cell estimates)"
    }
    if e(J) == 1 {
        di as text "  Only one cell, so there is nothing to pool."
    }
    else if inlist("`e(gamma_method)'", "sure", "sure_min") & !missing(e(risk_ratio)) {
        if e(J) <= 40 {
            di as text "  40 or fewer cells: the choice of gamma is noisy; compare with gamma(rule)."
        }
        di as text "  The risk ratio does not account for choosing gamma, so it is optimistic."
    }
    if e(risk_ratio) < 0 {
        di as text "  A negative risk ratio is possible because SURE is a noisy estimate."
    }
end
