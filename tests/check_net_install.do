version 16.0
// Run this do-file in a fresh batch session. Isolate installation from the
// user's PLUS directory and restore paths and data if a check fails.
set more off
local oldpwd "`c(pwd)'"
local pkgdir "`c(pwd)'"
capture confirm file "`pkgdir'/ewgroup.pkg"
if (_rc) local pkgdir "`pkgdir'/.."
confirm file "`pkgdir'/ewgroup.pkg"
local oldplus "`c(sysdir_plus)'"
local oldado : copy global S_ADO
tempfile location
local installroot "`location'_install"
mkdir "`installroot'"
mkdir "`installroot'/plus"
preserve
capture noisily {
    sysdir set PLUS "`installroot'/plus"
    // Exclude the checkout and any user-installed copy from lookup.
    global S_ADO "BASE;PLUS"
    // Install from an empty directory. The example do-file is an ancillary
    // file: net install leaves it out, net get copies it to the current
    // directory, and net install with the all option does both.
    cd "`installroot'"
    net install ewgroup, from("`pkgdir'") replace
    capture confirm file "`installroot'/ewgroup_example.do"
    assert _rc != 0
    net get ewgroup, from("`pkgdir'") replace
    confirm file "`installroot'/ewgroup_example.do"
    erase "`installroot'/ewgroup_example.do"
    net install ewgroup, from("`pkgdir'") all replace
    confirm file "`installroot'/ewgroup_example.do"
    capture program drop ewgroup
    capture program drop ewgroup_core
    capture program drop _ewgroup_validate_outputs
    capture program drop _ewgroup_parse_gamma
    mata: mata clear
    which ewgroup
    which ewgroup_core
    which _ewgroup_validate_outputs
    which _ewgroup_parse_gamma
    findfile ewgroup_mata.mata
    findfile ewgroup.sthlp
    findfile ewgroup_core.sthlp
    clear
    input double(beta_hat se_hat)
    -1.10 .200
    -0.95 .235
     0.20 .212
     0.27 .245
     1.30 .224
    end
    ewgroup beta_hat, se(se_hat) generate(theta)
    assert !missing(theta)
    assert e(sample) == 1
    ewgroup_core beta_hat, se(se_hat) generate(legacy)
    assert abs(theta - legacy) < 1e-12
    ewgroup beta_hat, se(se_hat) generate(compact) nomatrices
    assert abs(theta - compact) < 1e-12
    // Raw data: cell means.
    clear
    set obs 40
    generate byte g = ceil(_n / 5)
    generate double y = g / 4 + sin(_n)
    ewgroup y, group(g) generate(theta_raw)
    assert !missing(theta_raw)
    assert e(N) == 40 & e(J) == 8 & e(d) == 1
}
local rc = _rc
restore
sysdir set PLUS "`oldplus'"
global S_ADO `"`oldado'"'
cd "`oldpwd'"
if (`rc') exit `rc'
display as result "local net install check passed"
