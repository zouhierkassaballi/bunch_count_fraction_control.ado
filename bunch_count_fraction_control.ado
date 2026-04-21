*! bunch_count_fraction_control.ado
*! Bunching estimator with optional bin-level controls and donor-side specification
*! Author: Zouhier Kassaballi
*! Based on the methodology of Chetty et al. (2011), Ito & Sallee (2018) and bunch_count_fraction.ado command by Mortenson & Whitten (2020).

/*
--------------------------------------------------------------------------------
  MOTIVATION & METHODOLOGICAL CONTRIBUTION
--------------------------------------------------------------------------------
  Standard bunching estimators (e.g., Chetty et al., 2011) rely on fitting a 
  smooth polynomial to the observed distribution to estimate a counterfactual. 
  This approach assumes that, absent the incentive, the underlying distribution 
  would be smooth.

  However, in many empirical settings—such as higher education credits, wage 
  data, or vehicle weights—distributions exhibit "structural heaping" or 
  natural spikes at round numbers (e.g., multiples of 5, 10, or 100). These 
  heaps are often artifacts of the data generation process (e.g., course sizes) 
  rather than behavioral responses to the specific threshold being studied.

  A standard polynomial cannot fit these structural spikes. It will either:
  1. "Miss" the heaps, leaving large residuals that bias standard errors.
  2. Be "pulled up" by the heaps, artificially inflating the counterfactual 
     at the bunching threshold and biasing the bunching estimate (b) downward.

  METHODOLOGY:
  This command implements the "Fixed Effects" correction proposed by Ito and 
  Sallee (2018). It extends the standard bunching estimator by allowing the 
  user to include bin-level control variables (dummies) in the counterfactual 
  regression. 
  
  By controlling for structural heaps (e.g., multiples of 5) during the 
  polynomial fit, the estimator:
  - Absorbs the "natural" spikes into the structural model.
  - Generates a counterfactual that preserves the natural lumpiness of the data.
  - Isolates the "excess mass" at the bunching threshold that is purely 
    attributable to the incentive, distinct from structural rounding.

--------------------------------------------------------------------------------
  KEY FEATURES (WHAT IS NEW)
--------------------------------------------------------------------------------
  1. Controls Option:
     Allows users to pass a list of indicator variables (e.g., heap_5, heap_10)
     directly into the estimation. The command automatically adjusts the design 
     matrix and ensures the counterfactual reflects these structural features.

  2. Flexible Donor Selection:
     Standard estimators often default to using "right-side" donors (assuming 
     bunching comes from above). This command allows precise control over the 
     donor region via the `donorside()` option (left, right, or both) and 
     explicit window restrictions (`ldon_low`, `rdon_high`, etc.). This is 
     critical for contexts like education where bunching may be driven by 
     "reaching" from below (loss aversion) rather than "stopping" from above.

  3. Robust Integration Constraint:
     The iterative procedure that shifts the counterfactual to satisfy the 
     integration constraint has been updated to respect donor-side selections, 
     ensuring that "missing mass" is only refilled from valid donor regions.

--------------------------------------------------------------------------------
  SYNTAX & USAGE
--------------------------------------------------------------------------------
  bunch_count_fraction_control income_var count_var , bpoint(#) [options]

  REQUIRED:
  - income_var: The running variable (e.g., credit points, income).
  - count_var:  The frequency/count of observations in each bin.
  - bpoint(#):  The reference point (kink/notch) to analyze.

  KEY OPTIONS:
  - controls(varlist): A list of binary variables indicating structural heaps.
                       IMPORTANT: Do NOT include a dummy for the bunching point 
                       itself, as this would absorb the effect you are trying 
                       to measure.
  
  - donorside(string): Determines which side of the distribution is used to 
                       satisfy the integration constraint.
                       - "right" (Default): Standard tax bunching assumption.
                       - "left":  Appropriate if agents "reach" from below.
                       - "both":  Allows mass to come from both sides.

  - ldon_low(#) / ldon_high(#): Restrict the Left Donor window (relative to bpoint).
  - rdon_low(#) / rdon_high(#): Restrict the Right Donor window (relative to bpoint).
                                Use these to "bridge" over local dips or holes.
*! Defaults:
- donorside(right)
- rdon_low(1) rdon_high(5)

  EXAMPLE:
  // Estimate bunching at 30, controlling for heaps at 5, 10, 15...
  // and using donors from both sides but skipping the "hole" at 25-29.
  
  bunch_count_fraction_control credits frequency, bpoint(30) ///
      controls(heap_5 heap_10 heap_15 heap_20 heap_25 heap_35) ///
      donorside(both) ldon_high(-6) rdon_low(6) ///
      plot(1)

--------------------------------------------------------------------------------
  DISCLAIMER
--------------------------------------------------------------------------------
  This software is provided "as is" without warranty of any kind. It is a 
  modification of the code originally provided by Mortenson and Whitten (2020), 
  adapted to support covariate controls and flexible donor specifications. 
  Researchers should verify results against standard benchmarks. Usage is at own risk.
*/


cap program drop bunch_count_fraction_control
program define bunch_count_fraction_control , rclass
    version 10
    syntax varlist(min=2 max=2 numeric) [if] [in] [ ,              ///
        /* Controls */                                              ///
        controls(varlist numeric)                                   ///
        /* NEW: Donor options */                                    ///
        donorside(string)                                           ///
        ldon_low(integer -5) ldon_high(integer -1)                  ///
        rdon_low(integer  1) rdon_high(integer  5)                  ///
        /* BunchEngine Options */                                   ///
        int2one(integer 1) max_it(integer 200) nboot(integer 0)     ///
        degree(integer 7) binwidth(real 200) bpoint(real 0)         ///
        frac(real 1) ig_low(integer -50) ig_high(integer 50)        ///
        low_bunch(integer -7) high_bunch(integer 7)                 ///
        step_method(string)                                         ///
        /* PlotEngine Options */                                    ///
        plot(integer 0) plot_fit(integer 1)                         ///
        graph_title(string) graph_step(integer 10)                  ///
        use_xline(integer 1) xline(real 0)                          ///
        use_xline2(integer 0) xline2(real 0)                        ///
        use_xline3(integer 0) xline3(real 0)                        ///
        use_xtitle(integer 1) xtitle(string)                        ///
        x_axis_divisor(real 1)                                      ///
        use_ytitle(integer 1) ytitle(string) outvar(string)         ///
        /* Debug Options */                                         ///
        set_trace(integer 0) di_time(integer 0)                     ///
        ]

    if `di_time'==1 noi di as yellow "$S_TIME begin"

    quietly {

        * LOGISTICS
        local income "`1'"
        local count  "`2'"

        if substr(`"`count'"',-1,1)==","{
            local lngth = length(`"`count'"')-1
            local count = substr(`"`count'"',1,`lngth')
        }

        * donorside default + validation
        local dside = lower("`donorside'")
        if "`dside'"=="" local dside "right"
        if !inlist("`dside'","right","left","both") {
            di as error "donorside() must be one of: right, left, both"
            exit 198
        }

        * sanity checks for donor windows
        if `ldon_low' > `ldon_high' {
            di as error "ldon_low() must be <= ldon_high()"
            exit 198
        }
        if `rdon_low' > `rdon_high' {
            di as error "rdon_low() must be <= rdon_high()"
            exit 198
        }

        * step_method default
        if "`step_method'"=="" local step_method "round"

        * outvar default only when plotting
        if "`outvar'"=="" & `plot'==1 local outvar "out"

        * DEFINING TEMPORARY VARIABLES
        tempvar touse relevant_est inc_grp_est

        * MARK RELEVANT OBSERVATIONS
        mark `touse' `if' `in'

        * SET TRACE OPTION
        if `set_trace'~=0{
            cap set trace on
            set tracedepth `set_trace'
        }
        else{
            cap set trace off
        }

        * DEAL WITH UNSPECIFIED XTITLE AND YTITLE
        if `use_xtitle'==0 {
            local xtitle_command = ""
        }
        else {
            if `"`xtitle'"'=="" local xtitle_command `" xtitle("Bin group") "'
            else                local xtitle_command `" xtitle(`"`xtitle'"') "'
        }
        if `use_ytitle'==0 {
            local ytitle_command = ""
        }
        else {
            if `"`ytitle'"'=="" local ytitle_command `" ytitle("Frequency") "'
            else                local ytitle_command `" ytitle(`"`ytitle'"') "'
        }

        * EXTRACT SORT ORDER
        qui describe , short varlist
        local sortlist = r(sortlist)

        * GET WORKING DIRECTORY
        local init_dir = c(pwd)

        * MISCELLANEOUS
        local n_ig = `ig_high' - `ig_low' + 1

        * CHECK THAT EACH BIN ONLY OCCURS ONCE (within the estimation range)
        local lw = (`bpoint'+`ig_low'*`binwidth')
        local hi = (`bpoint'+`ig_high'*`binwidth')
        local incomerange `" `income'>= `lw' & `income'<= `hi' "'

        qui tab `income' if `touse' & `incomerange' , matcell(FREQcheck)
        local nrf = rowsof(FREQcheck)
        matrix help = J(1,`nrf',1)*FREQcheck
        if help[1,1]!=`nrf' {
            di as error "Bins are not unique"
            exit 110
        }

        * DEFINE BINS RELATIVE TO BUNCH-POINT
        g `inc_grp_est' = `step_method'((`income' - `bpoint')/`binwidth')

        * FORM INDICATOR VARIABLES FOR OBSERVATIONS RELEVANT TO ESTIMATION
        g byte `relevant_est' = `touse' & (`inc_grp_est' <= `ig_high') & (`inc_grp_est' >= `ig_low')
        replace `inc_grp_est' = . if `relevant_est'~=1

        * CHECK THAT BUNCH-POINT EXISTS IN DATA
        qui count if `inc_grp_est'==0
        if r(N)==0 {
            di as error "Bunchpoint `bpoint' does not exist as an income group in the data"
            exit 110
        }

        * CHECK THAT THERE ARE NO HOLES IN THE SAMPLE DISTRIBUTION
        qui count if `relevant_est'==1
        if r(N)!=`n_ig' {
            di as error "There are holes in the distribution"   _newline ///
                        "of observations that satisfy "         _newline ///
                        "`if' `in'"                             _newline ///
                        "and for whom bins are between "        _newline ///
                        `lw' " and " `hi'                       _newline ///
                        "when using binwidth `binwidth' around bpoint `bpoint'"
            exit 110
        }

        * validate controls are non-missing in relevant window
        if `"`controls'"' != "" {
            foreach c of varlist `controls' {
                capture confirm numeric variable `c'
                if _rc {
                    di as error "controls(): variable `c' is not numeric (or not found)."
                    exit 198
                }
                qui count if `relevant_est'==1 & missing(`c')
                if r(N)>0 {
                    di as error "controls(): variable `c' has missing values within the estimation window."
                    exit 459
                }
            }
        }

        * PRE-COLLAPSE SAMPLE SIZE (sum of counts in estimation window)
        tempvar numobs1
        egen double `numobs1' = sum(`count') if `relevant_est'==1
        qui su `numobs1'
        local numobs = r(max)
        scalar numobs = `numobs'
        drop `numobs1'

        if `di_time'==1 noi di as yellow "$S_TIME mkmat"
        sort `inc_grp_est'

        * SAFE MATRIX CREATION
        mkmat `inc_grp_est' if `relevant_est'==1, matrix(IG)
        mkmat `count'       if `relevant_est'==1, matrix(FREQ)

        local control_mat_name ""
        if `"`controls'"' != "" {
            mkmat `controls' if `relevant_est'==1, matrix(CONTROLS)
            local control_mat_name "CONTROLS"
        }

        ***** BunchingCalc (MATA) *****
        if `di_time'==1 noi di as yellow "$S_TIME regress begin"
        mata: bunch_reg_ctrl("IG","FREQ","`control_mat_name'",`binwidth',`degree', ///
                `low_bunch',`high_bunch',`max_it',`nboot',`int2one',`frac', ///
                "`dside'",`ldon_low',`ldon_high',`rdon_low',`rdon_high')
        if `di_time'==1 noi di as yellow "$S_TIME regress end"

        local n_it = scalar(n_it)
        if -n_it<=-`max_it'  noi di as red "No convergence (or empty donor region)"

        local b                = scalar(b)
        local b_se             = scalar(b_se)
        local bn               = scalar(bn)
        local people_nearbunch = scalar(people_nearbunch)
        local rows             = rowsof(IG)

        * FORMAT OUTPUT (display only)
        local output "b b_se bn people_nearbunch"
        foreach outp of local output {
            bunch_count_pseudo_sigdig2_ctrl , ndig(4) inval(``outp'')
            local `outp'2 = r(sigstring)
        }

        * OUTPUT RESULTS BEFORE PLOT
        noi di as green "Number of obs in plot: `numobs'"
        noi di as green "nearbunch `people_nearbunch'"
        noi di as green "bn `bn2'"
        noi di as green "b `b2'"
        noi di as green "b_se `b_se2'"
        noi di as green "iterations: `n_it' (`max_it' means did not converge)"
        * Display donor configuration (show ONLY active donor window(s))
local donor_msg ""
if "`dside'"=="right" {
    local donor_msg "active donor window: right=[`rdon_low',`rdon_high']"
}
else if "`dside'"=="left" {
    local donor_msg "active donor window: left=[`ldon_low',`ldon_high']"
}
else if "`dside'"=="both" {
    local donor_msg "active donor windows: left=[`ldon_low',`ldon_high'], right=[`rdon_low',`rdon_high']"
}
noi di as green "donorside: `dside'   `donor_msg'"


        **** PLOT / WRITE OUTVARS ****
        if `plot'==1 | "`outvar'"!="" {
            bunch_count_fraction_ctrl_plot `income' , condition(`"`if' `in'"')                                   ///
                plot(`plot') plot_fit(`plot_fit') graph_step(`graph_step') graph_title(`graph_title')       ///
                ig_low(`ig_low') ig_high(`ig_high') use_xline(`use_xline') xline(`xline')                   ///
                use_xline2(`use_xline2') xline2(`xline2') use_xline3(`use_xline3') xline3(`xline3')         ///
                step_method(`step_method') bpoint(`bpoint')                                                 ///
                binwidth(`binwidth') di_time(`di_time') b2(`b2') b_se2(`b_se2') bn2(`bn2') degree(`degree') ///
                use_xtitle(`use_xtitle') `xtitle_command' x_axis_divisor(`x_axis_divisor')                  ///
                use_ytitle(`use_ytitle') `ytitle_command' outvar(`outvar') n_it(`n_it')
        }

        **** RETURN RESULTS (numeric, full precision) ****
        return scalar b                = `b'
        return scalar b_se             = `b_se'
        return scalar bn               = `bn'
        return scalar people_nearbunch = `people_nearbunch'
        return scalar n_it             = `n_it'
        return scalar rows             = `rows'
        return scalar numobs           = `numobs'
        return local  donorside        "`dside'"
        return scalar ldon_low         = `ldon_low'
        return scalar ldon_high        = `ldon_high'
        return scalar rdon_low         = `rdon_low'
        return scalar rdon_high        = `rdon_high'
		return local donorside "`dside'"
if "`dside'"=="right" {
    return scalar donor_low  = `rdon_low'
    return scalar donor_high = `rdon_high'
}
else if "`dside'"=="left" {
    return scalar donor_low  = `ldon_low'
    return scalar donor_high = `ldon_high'
}
else {
    return scalar ldon_low   = `ldon_low'
    return scalar ldon_high  = `ldon_high'
    return scalar rdon_low   = `rdon_low'
    return scalar rdon_high  = `rdon_high'
}

    }

    qui cd "`init_dir'"
    cap sort `sortlist'
    if `di_time'==1 noi di as yellow "$S_TIME end"
end


*******************************************************
* SUPPORTING STATA PROGRAMS
*******************************************************

cap program drop bunch_count_fraction_ctrl_plot
program define   bunch_count_fraction_ctrl_plot
    version 10
    syntax varname(numeric) ,                                                                          ///
        condition(string) degree(integer) n_it(integer) outvar(string)                                   ///
        [ graph_step(integer 4) graph_title(string) plot(integer 1) plot_fit(integer 1)                  ///
        step_method(string) bpoint(real 0) binwidth(real 1000) ig_low(integer 0) ig_high(integer 0)      ///
        use_xline(integer 1) use_xline2(integer 0) use_xline3(integer 0) xline(real 0)                   ///
        xline2(real 0) xline3(real 0) di_time(integer 0) x_axis_divisor(real 1)                          ///
        bn2(real 0) b2(real 0) b_se2(real 0)                                                             ///
        use_xtitle(integer 1) xtitle(string) use_ytitle(integer 1) ytitle(string) ]

    local income "`1'"
    local rows = rowsof(IG)

    * SET TITLES
    if `use_xtitle'==0 local xtitle_command = ""
    else if `"`xtitle'"'=="" local xtitle_command `" xtitle("Bin Group") "'
    else local xtitle_command `" xtitle(`"`xtitle'"') "'

    if `use_ytitle'==0 local ytitle_command = ""
    else if `"`ytitle'"'=="" local ytitle_command `" ytitle("Frequency") "'
    else local ytitle_command `" ytitle(`"`ytitle'"') "'

    * SAVE MATRIX OF INCOME, FREQUENCIES AND COUNTERFACTUALS
    if `di_time'==1 noi di as yellow "Write matrix to data $S_TIME"

    local justafter  = `rows'+1
    local a_bit_more = `rows'+10
    forval i=1/3 {
        cap confirm variable `outvar'`i' , exact
        if _rc~=0 {
            qui g float `outvar'`i'=.
        }
        else if _N<100000 {
            qui replace `outvar'`i'=. 
        }
        else {
            forval j=`justafter'/`a_bit_more' {
                qui replace `outvar'`i' = . in `j'
            }
        }
    }

    forval i=1/`rows'{
        replace `outvar'1 = IG[`i',1]        in `i'
        replace `outvar'2 = FREQ[`i',1]      in `i'
        replace `outvar'3 = y_counter[`i',1] in `i'
    }
    replace `outvar'1 = `outvar'1 + `step_method'(`bpoint'/`binwidth')
    replace `outvar'1 = `outvar'1*`binwidth'/`x_axis_divisor'

    if `plot'==1 {

        local ig_low  = `ig_low'  + `step_method'(`bpoint'/`binwidth')
        local ig_high = `ig_high' + `step_method'(`bpoint'/`binwidth')

        local ig_low     = `ig_low'*`binwidth'/`x_axis_divisor'
        local ig_high    = `ig_high'*`binwidth'/`x_axis_divisor'
        local graph_step = `graph_step'*`binwidth'/`x_axis_divisor'

        * Build one xline() list from xline/xline2/xline3
        local xlinelist ""
        if inlist(`use_xline',1,2) {
            local x1 = (`bpoint'/`binwidth' + `xline')*`binwidth'/`x_axis_divisor'
            local xlinelist "`xlinelist' `x1'"
        }
        if inlist(`use_xline2',1,2) {
            local x2 = (`bpoint'/`binwidth' + `xline2')*`binwidth'/`x_axis_divisor'
            local xlinelist "`xlinelist' `x2'"
        }
        if inlist(`use_xline3',1,2) {
            local x3 = (`bpoint'/`binwidth' + `xline3')*`binwidth'/`x_axis_divisor'
            local xlinelist "`xlinelist' `x3'"
        }
        local xlineopt ""
        if trim("`xlinelist'")!="" local xlineopt "xline(`xlinelist')"

        noi di `"`income'"' `"`condition' "' `"bn `bn2' b `b2' b_se `b_se2' degree `degree' nit `n_it' "'

        if `plot_fit' == 1 {
            qui scatter `outvar'2 `outvar'1 in 1/`rows' ,                                            ///
                c(l) xlabel(`ig_low'(`graph_step')`ig_high') msize(small) msymbol(o)                 ///
                graphregion(fcolor(white)) title("`graph_title'") `xlineopt'                          ///
                legend(off) `xtitle_command' `ytitle_command'                                        ///
                || scatter `outvar'3 `outvar'1 in 1/`rows' , c(l) msymbol(none)
        }
        else {
            qui scatter `outvar'2 `outvar'1 in 1/`rows' ,                                             ///
                c(l) xlabel(`ig_low'(`graph_step')`ig_high') msize(small) msymbol(o)                  ///
                graphregion(fcolor(white)) title("`graph_title'") `xlineopt'                          ///
                legend(off) `xtitle_command' `ytitle_command'
        }
    }
end


cap program drop bunch_count_pseudo_sigdig2_ctrl
program define   bunch_count_pseudo_sigdig2_ctrl , rclass
    version 10
    syntax , ndig(integer) inval(real)

    local in = round(`inval'*(10^(`ndig'))) / (10^(`ndig'))
    local sign ""
    if substr("`in'",1,1)=="-" {
        local sign "-"
        local in = abs(`in')
    }

    local n = `ndig'+1
    if `in'<1 {
        local out = substr("`in'",1,`n')
        local out "`sign'0`out'"
    }
    else if `in'<(10^(`ndig'-1)) & `in'>=1 {
        local out = substr("`in'",1,`n')
        local out "`sign'`out'"
    }
    else {
        local out = string(abs(round(`inval')))
        local out "`sign'`out'"
    }
    return local sigstring "`out'"
end


******************************************************************
* SUPPORTING MATA PROGRAMS (CONTROLS + DONOR WINDOWS)
******************************************************************

capture mata: mata drop bunch_reg_ctrl()
capture mata: mata drop bunch_corr_prop_ctrl()

version 10
mata:
mata set matastrict on

void bunch_reg_ctrl(
    string scalar  IG_name,
    string scalar  FREQ_name,
    string scalar  C_name,
    real   scalar  binwidth,
    real   scalar  degree,
    real   scalar  low,
    real   scalar  high,
    real   scalar  max_it,
    real   scalar  NBOOT,
    real   scalar  inttoone,
    real   scalar  frac,
    string scalar  donorside,
    real   scalar  ldon_low,
    real   scalar  ldon_high,
    real   scalar  rdon_low,
    real   scalar  rdon_high
)
{
    real matrix  X, X_nodum, XXinvX, Poly, Dummies, C, y_counter_plus, y_counter_plus_j, FREQ_j_plus
    real matrix  XtX, XtX_inv
    real colvector  IG, FREQ, FREQ_donor, FREQ_donor_half, FREQ_j, cons, zero, agg, poly_1, y_hat, y_counter, Y_new, y_counter_j,
                    beta_hat, beta_hat_nodum, beta_hat_dum, beta_hat_j, beta_hat_nodum_j, beta_hat_dum_j,
                    b_boot, error_adj, draw_j, pick_donor, pick_mass, pick_bunch, pick_left, pick_right, resample,
                    FREQ_j_donor, FREQ_j_donor_half
    real scalar  ndum, rows, xcols, minim, first_bunch_IG, people_nearbunch, people_nearbunch_j, bn, bn_total, bn_total_j, i, j,
                 last_left_IG, last_bunch_IG, last_nodum_b, first_dummy_b, mn, se, n_it, b, n_it_j, b_j, bn_j, b_se,
                 nctrl

    IG   = st_matrix(IG_name)
    FREQ = st_matrix(FREQ_name)

    if (C_name != "") {
        C     = st_matrix(C_name)
        nctrl = cols(C)
    }
    else {
        nctrl = 0
    }

    minim = colmin(IG)
    rows  = rows(IG)

    ndum  = high - low + 1
    xcols = 1 + degree + nctrl + ndum

    last_left_IG   = low - minim
    first_bunch_IG = last_left_IG + 1
    last_bunch_IG  = last_left_IG + ndum

    last_nodum_b   = 1 + degree + nctrl
    first_dummy_b  = last_nodum_b + 1

    cons = J(rows,1,1)

    // Polynomial in IG
    mn     = (cons'*IG)/(cons'*cons)
    poly_1 = IG:-mn
    se     = (sqrt(cross(poly_1,poly_1)/rows))
    poly_1 = poly_1 / se
    Poly   = poly_1
    for (i=2; i<=degree; i++) Poly = Poly, poly_1:^i

    // Bunching-window dummies
    Dummies = J(rows,ndum,.)
    agg     = J(rows,1,0)
    i       = 0
    for (j=first_bunch_IG; j<=last_bunch_IG; j++) {
        i = i + 1
        Dummies[.,i] = e(j,rows)'
        agg[j] = 1
    }

    // Design matrices
    X_nodum = cons, Poly
    if (nctrl>0) X_nodum = X_nodum, C
    X       = X_nodum, Dummies

    // More robust inversion with fallback
    XtX     = cross(X,X)
    XtX_inv = invsym(XtX)
    if (any(diagonal(XtX_inv):==.)) XtX_inv = pinv(XtX)
    XXinvX  = XtX_inv*X'

    st_matrix("X", X)

    // ----- Donor indicators (restricted windows in IG units) -----
    pick_bunch = (IG:>=low) :& (IG:<=high)

    pick_left  = (IG:>=ldon_low) :& (IG:<=ldon_high)
    pick_right = (IG:>=rdon_low) :& (IG:<=rdon_high)

    // Exclude bunching window from donors (safety)
    pick_left  = pick_left  :& (1:-pick_bunch)
    pick_right = pick_right :& (1:-pick_bunch)

    if (donorside=="left") {
        pick_donor = pick_left
        pick_mass  = (IG:<=high)          // left + bunch
    }
    else if (donorside=="both") {
        pick_donor = (pick_left :| pick_right)
        pick_mass  = J(rows,1,1)          // whole distribution
    }
    else {
        // default: "right"
        pick_donor = pick_right
        pick_mass  = (IG:>=low)           // bunch + right
    }

    // Donor-floor helper (only in donor bins)
    FREQ_donor      = pick_donor :* FREQ
    FREQ_donor_half = FREQ_donor * 0.5
    // ------------------------------------------------------------

    // Initial fit
    beta_hat        = XXinvX*FREQ
    beta_hat_nodum  = beta_hat[1..last_nodum_b]
    beta_hat_dum    = beta_hat[first_dummy_b..xcols]

    y_counter       = X_nodum * beta_hat_nodum
    y_counter_plus  = (y_counter, FREQ_donor_half)
    y_counter       = rowmax(y_counter_plus)

    bn_total = colsum(beta_hat_dum)
    bn       = frac*bn_total

    Y_new = FREQ
    n_it  = 0
    if (inttoone==1) {
        bunch_corr_prop_ctrl(max_it, n_it, bn, bn_total, FREQ, y_counter, Y_new, beta_hat, beta_hat_dum, X_nodum, XXinvX, cons,
                             pick_donor, pick_mass, last_nodum_b, first_dummy_b, xcols, frac)
    }

    // Main estimates
    beta_hat_dum     = beta_hat[first_dummy_b..xcols]
    people_nearbunch = agg' * FREQ
    bn_total         = colsum(beta_hat_dum)
    bn               = frac*bn_total
    b                = bn/(bn + people_nearbunch - bn_total)

    // Update counterfactual
    y_hat          = X * beta_hat
    beta_hat_nodum = beta_hat[1..last_nodum_b]
    y_counter      = X_nodum * beta_hat_nodum
    y_counter_plus = (y_counter, FREQ_donor_half)
    y_counter      = rowmax(y_counter_plus)

    // Bootstrap SEs
    if (NBOOT<=1) {
        b_se = .
    }
    else {
        error_adj = Y_new - y_hat
        b_boot    = J(NBOOT,1,0)

        for (j=1; j<=NBOOT; j++) {

            draw_j   = ceil(uniform(rows,1)*rows)
            resample = error_adj[draw_j]
            FREQ_j   = y_hat + resample

            zero        = cons - cons
            FREQ_j_plus = (FREQ_j, zero)
            FREQ_j      = rowmax(FREQ_j_plus)

            beta_hat_j       = XXinvX * FREQ_j
            beta_hat_nodum_j = beta_hat_j[1..last_nodum_b]
            beta_hat_dum_j   = beta_hat_j[first_dummy_b..xcols]

            // donor-floor for bootstrap counterfactual
            FREQ_j_donor      = pick_donor :* FREQ_j
            FREQ_j_donor_half = FREQ_j_donor * 0.5

            y_counter_j      = X_nodum * beta_hat_nodum_j
            y_counter_plus_j = (y_counter_j, FREQ_j_donor_half)
            y_counter_j      = rowmax(y_counter_plus_j)

            bn_total_j = colsum(beta_hat_dum_j)
            bn_j       = frac*bn_total_j

            Y_new  = FREQ_j
            n_it_j = 0
            if (inttoone==1) {
                bunch_corr_prop_ctrl(max_it, n_it_j, bn_j, bn_total_j, FREQ_j, y_counter_j, Y_new, beta_hat_j, beta_hat_dum_j, X_nodum, XXinvX, cons,
                                     pick_donor, pick_mass, last_nodum_b, first_dummy_b, xcols, frac)
            }

            beta_hat_dum_j     = beta_hat_j[first_dummy_b..xcols]
            people_nearbunch_j = agg' * FREQ_j
            bn_total_j         = colsum(beta_hat_dum_j)
            bn_j               = frac*bn_total_j
            b_j                = bn_j/(bn_j + people_nearbunch_j - bn_total_j)

            b_boot[j] = b_j
        }

        b_se = sqrt(quadvariance(b_boot))
    }

    st_numscalar("b", b)
    st_numscalar("b_se", b_se)
    st_numscalar("n_it", n_it)
    st_numscalar("bn", bn)
    st_numscalar("people_nearbunch", people_nearbunch)
    st_matrix("beta_hat", beta_hat)
    st_matrix("y_counter", y_counter)
}

end


version 10
mata:
mata set matastrict on

void bunch_corr_prop_ctrl(
    real scalar max_it,
    real scalar n_it,
    real scalar bn,
    real scalar bn_total,
    real colvector Y,
    real colvector y_counter,
    real colvector Y_new,
    real colvector beta_hat,
    real colvector beta_hat_dum,
    real matrix X_nodum,
    real matrix XXinvX,
    real colvector cons,
    real colvector pick_donor,
    real colvector pick_mass,
    real scalar last_nodum_b,
    real scalar first_dummy_b,
    real scalar xcols,
    real scalar frac
)
{
    real scalar extra, mass_donor_Y_new, mass_mass_counter, mass_mass_actual
    real colvector shift, Y_donor
    real matrix y_counter_plus, Y_new_plus

    n_it = 0

    mass_mass_actual  = pick_mass' * Y
    Y_donor           = pick_donor :* Y

    mass_donor_Y_new  = pick_donor' * Y_new
    mass_mass_counter = pick_mass' * y_counter

    extra = mass_mass_actual - (mass_mass_counter + (1-frac)*bn_total)

    // If donor region is empty, nothing to scale -> stop with non-convergence signal
    if (mass_donor_Y_new <= 0) {
        n_it = max_it
        return
    }

    while (abs(extra)>1 & n_it<max_it) {

        n_it  = n_it + 1

        // Scale only donor region; one common proportional adjustment
        shift = cons + ( pick_donor * (extra/mass_donor_Y_new) )
        Y_new = Y_new :* shift

        // Do not allow Y_new to fall below observed in donor region
        Y_new_plus = (Y_new, Y_donor)
        Y_new      = rowmax(Y_new_plus)

        beta_hat     = XXinvX * Y_new
        beta_hat_dum = beta_hat[first_dummy_b..xcols]

        y_counter      = X_nodum * beta_hat[1..last_nodum_b]
        y_counter_plus = (y_counter, (Y_donor*0.5))
        y_counter      = rowmax(y_counter_plus)

        bn_total = colsum(beta_hat_dum)
        bn       = frac*bn_total

        mass_donor_Y_new  = pick_donor' * Y_new
        mass_mass_counter = pick_mass' * y_counter
        extra = mass_mass_actual - (mass_mass_counter + (1-frac)*bn_total)

        if (mass_donor_Y_new <= 0) {
            n_it = max_it
            return
        }
    }
}

end

exit
