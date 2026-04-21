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

  However, in many empirical settings‚Äîsuch as higher education credits, wage 
  data, or vehicle weights‚Äîdistributions exhibit "structural heaping" or 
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
