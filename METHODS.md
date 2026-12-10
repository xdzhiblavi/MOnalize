# Abstract
Predicting substituent effects in ambident systems remains challenging because standard electronic descriptors often fail to capture the competing pathways. This project focuses on the ambident nitronate system (R−C(...)=N−(O<sup>−</sup>)−O<sup>−</sup>), which offers either the R-substituted carbon or the nitronate oxygen for the nucleophilic attack. To characterize each pathway, we define targets as relative energies between states (including cross-path targets and composite barriers) and correlate them with various electronic descriptors using a univariate-first statistical protocol. We find that the two pathways cannot be distinguished by the standard charge/orbital-control model: while the σ-type descriptor σ<sub>p</sub><sup>-H</sup> resolves the C-attack, it is uninformative for the O-attack, and the HOMO-LUMO gap also fails to improve the model. We show that this is not arbitrary but a consequence of the two pathways engaging different types of delocalization.

To explain this, we map all reaction states onto an empirical two-dimensional space derived directly from Lewis structures in which each axis is a type of delocalization: the X-axis tracks delocalization over the nitronate π system, i.e. the balance between nitronate resonance forms; the Y-axis tracks delocalization of the oxygen lone pair into the forming O–C bond, measured as oxygen covalent involvement (O-C bond orders with an O-N bond order correction). Along the C-attack pathway (IM→TS1→P1), oxygen remains an anionic spectator, and σ<sub>p</sub><sup>-H</sup> resolves all corresponding targets despite the drastic resonance shift. Meanwhile, the second type becomes operational as the C–O bond forms, and local oxygen nucleophilicity is additionally required (Q<sup>2</sup>(σp-H + ρO_HOMO) = 0.79).

For cross-path transitions, which force simultaneous reorganization of both delocalization types, σ<sub>p</sub><sup>-H</sup> is anti-informative (Q<sup>2</sup><0). Here, the substituent's electronic stabilization of the C=N framework directly opposes the electron flow required toward oxygen, causing σ<sub>p</sub><sup>-H</sup> to predict the wrong energy trend. These targets instead require descriptors that track the spatial polarization of frontier orbital density between carbon and nitrogen.
Finally, the composite rate-determining barrier dGa requires both the global substituent effect and the carbon's local electrophilicity (Q<sup>2</sup>(σ<sub>p</sub><sup>-H</sup> + ρC_LUMO) = 0.72). This composite target integrates the descriptor requirements of its contributors: the σ<sub>p</sub><sup>-H</sup> is inherited from the direct O-attack (IM → TS2, σ<sub>p</sub><sup>-H</sup> + ρO_HOMO), while the oxygen-attack transition state (P1 → TS2) requires tracking the polarization of the LUMO density between carbon and nitrogen. The contribution from ρC_LUMO is strongest, since dGa discriminates the oxygen stabilization factor by construction and this influence cancels out.
<br>

By demonstrating that descriptor requirements are dictated by structural reorganization metrics that can be derived from Lewis structures, we provide a method for selecting descriptors without the need for calculations. This defines the regimes where global substituent parameters are insufficient and the local site-projected densities or polarization (density changes between atoms) descriptors (or their more rigorous versions) are mandatory.

 # 2D STATE-SPACE

This is a diagnostic tool for structural variance along the reaction coordinate which helps visualize the descriptors' limits. 

The intermediate IM is an |O<sup>-</sup>>-dominant resonance structure (Figure 1, under X-axis), supported by the electron density distribution in the occupied molecular orbitals across the substituent set (and reproduced on the truncated fragment used for local descriptors, Figure 5). The 2D space is defined by the nature of the reorganization: the X-axis tracks delocalization over the nitronate π-system, and the Y-axis tracks delocalization of the oxygen lone pair (covalent involvement). The C-attack pathway maps along the base of this space (X-axis), where only the first type of delocalization changes; the O-attack pathway rises along the Y-axis as the second type becomes operational.

Diagonal transitions engage both types at once. What determines the required descriptor is therefore not the absolute position of a state in this space but how the two states differ within the target of interest.

<br>
<p align='center'>
  <img src="assets/vbscd-matric.png" alt="Alt text for accessibility" width="80%">
  <br>
  <sub>Figure 1. 2D space of states in the ambident nitronate reaction. X-axis tracks the balance between nitronate resonance forms |O<sup>-</sup>>> and |C<sup>-</sup>>>. according to the MO shapes (Figure 5), the |O<sup>-</sup>>> - form is more stable in both, the full IM structure and its isolated nitronate fragment. Y-axis represents oxygen covalent involvement, proxied by the O-C bond orders with an O-N bond order correction. Lines connect all pairs of states and represent targets (relative energies, here, electronic energies E are used). Labels show the best-model statistics obtained with caution: 1. the bivariate model is only chosen if it surpasses the best univariate one by Q<sup>2</sup> > 0.2 and 2. all covariate-descriptor models are excluded. dGa is a composite descriptor which determines the reaction outcome computed by the Curtin-Hammett principle since the TS1 barrier does not surpass 15 kcal/mol, so P1 and IM are in equilibrium.
Z=CO<sub>2</sub>Me, Ar=2-OMePh.
</p>
<br>
Targets are energy differences between pairs of states and correspond to the lines on Figure 2. The bivariate models are only accepted if they improve the Leave-One-Out Q<sup>2</sup> by at least 0.20 over the best single descriptor. Crucially, the primary factor determining the necessary descriptor is not the absolute position of a state, but how the two states differ within the target of interest.
<br>
<p align='center'>
  <img src="assets/matrec.png" alt="Alt text for accessibility" width="60%">
  <br>
  <sub> Figure 2. Best bivariate and univariate model fits for all targets and their Q<sup>2</sup>. Yellow defines both, LUMO carbon density (ρC_LUMO) and the polarization of the LUMO density between carbon and nitrogen (ρC_LUMO->ρN_LUMO). orange represents ρC_HOMO. cyan is for either ρR_HOMO or ρR_LUMO. red-oxygens, trout–(σ<sub>p</sub><sup>-H</sup> + ρO_HOMO).
</p>
<br>
Along the same pathway (IM→TS1→P1, IM→TS2→P2), the states differ mostly in one aspect (either resonance balance or oxygen environment). While C-attack is captured by a single σ<sub>p</sub><sup>-H</sup>, the O-attack requires oxygen nucleophilicity (σ<sub>p</sub><sup>-H</sup> + ρO_HOMO). For cross-path targets (TS2-TS1, P2-P1, P1-TS2, TS1-P2 – all diagonals), the states differ significantly in both aspects. Target TS1-TS2 is resolved by only ρO_HOMO, with no second descriptor able to improve the prediction. This shows that the σ<sub>p</sub><sup>-H</sup>-related variance cancels out when relative shifts along both axis are operational. TS1-P2 is still captured by σ<sub>p</sub><sup>-H</sup> + ρO_HOMO, but the prediction is weaker and the performance of ρC_HOMO rises. The similar single descriptor penetrates the P1-TS2 target (ρC_LUMO→ρN_LUMO), signifying that with a swap in dominant resonance structure and a change of oxygen environment, the limiting influence of R changes from supplying the oxygen to supporting the polarization of the LUMO density between carbon and nitrogen, which is a more general factor common to both reactive pathways.
<p align='center'>
  <img src="assets/PES1.png" alt="Alt text for accessibility" width="55%">
  <br>
  <sub>Figure 3A. Potential energy surface with "3" taken as a reference point and the σ<sub>p</sub><sup>-H</sup> gradient. σ<sub>p</sub><sup>-H</sup> is able to order some curves, which is consistent with the studied reaction being highly polar.
</p>
<br>
<p align='center'>
  <img src="assets/PES3.png" alt="Alt text for accessibility" width="55%">
  <br>
  <sub>Figure 3B. Potential energy surface with "3" taken as a reference point and the C->N polarization gradient. ρC_LUMO→ρN_LUMO categorizes substituted states by nitronate-contextual polarizability. CF<sub>3</sub> can be rationalized by concept of hyperconjugation.
</p>
<br>
<p align='center'>
  <img src="assets/PES2.png" alt="Alt text for accessibility" width="55%">
  <br>
  <sub>Figure 3C. Potential energy surface with "IM" taken as a reference point and the attacking-oxygen nucleophilicity gradient (ρO_HOMO).
</p>
<br>
The same pattern culminates for the P1-P2 target, where ρR_HOMO explains variance best. With two states distinct in both aspects compared, the substituent influence is best predicted by the substituent itself, not by how it influences the adjacent sites. Accordingly, this also exposes the model's limitations as the prediction is comparably weak. 

A slight lift towards P1 is dictated by the change in the N-O bond order going form 1 in IM to 2 in P1. This engages the 'Oxygen environment' axis Y, where the O-attack is signified by the C-O bond formation in a transition between IM and P2. As a consequence, the TS2-P2 is satisfied without ρO_HOMO, whereas TS1-P1 is weakly predicted by σ<sub>p</sub><sup>-H</sup> alone (0.44 instead of >0.7). This happens because the two path-depicting sides of the triangle are not completely orthogonal, which introduces the 'diagonal' character even to the like-path TS-P transitions. However, this diagonal distortion does not affect resting-state comparisons (IM-P2, IM-P1), because their much larger energy variance statistically overshadows the secondary perturbations from the non-dominant axis.

Finally, the activation barrier computed by the Curtin-Hammett principle because IM and P1 are in equilibrium, according to our caclulations, can be predicted by the σ<sub>p</sub><sup>-H</sup> + ρC_LUMO descriptor pair. This pair integrates the descriptor requirements of its contributors: σ<sub>p</sub><sup>-H</sup> is inherited from the direct O-attack (TS2-IM, σ<sub>p</sub><sup>-H</sup> + ρO_HOMO), while ρC_LUMO comes from the cross-path reorganization (TS2-P1, ρC_LUMO→ρN_LUMO). Because dGa cancels out the baseline oxygen stabilization by its definition, the barrier variance is dominated by the cross-path reorganization, making ρC_LUMO the dominant second descriptor.
 

# Different reactive sites respond to substituent variation differently

The site-projected densities are invariant descriptors: they are computed once on the truncated IM. For every C-attack target (IM→TS1, TS1→P1, IM→P1), σ<sub>p</sub><sup>-H</sup> alone resolves the fit (Q<sup>2</sup> > 0.7), and no site-projected density improves Q<sup>2</sup> by the 0.20 threshold. 

The structural reason is R's position. R attaches to the carbon sitting between the N–O bond that breaks and the C–O bond that forms. For the C-attack, the target measures the same reorganization that the resonance shift describes; the reaction coordinate and the resonance coordinate are aligned. σ<sub>p</sub><sup>-H</sup> is a descriptor that captures this exact variance. Because the target energy differences are essentially the resonance differences, whatever in target distinguishes the resonance structures is already captured by σ<sub>p</sub><sup>-H</sup>, leaving nothing for the site-projected densities to explain.

The O-attack exposes the limit of this alignment. The C=N bond can remain roughly intact while the O–C bond forms; the target variance therefore has a component that σ<sub>p</sub><sup>-H</sup> does not span. The forward O-attack (IM→TS2) fails with σ<sub>p</sub><sup>-H</sup> alone (Q<sup>2</sup> = 0.43) because σ<sub>p</sub><sup>-H</sup> captures the resonance-tracked variance but not the oxygen-local variance. It requires ρO_HOMO (σ<sub>p</sub><sup>-H</sup> + ρO_HOMO, Q<sup>2</sup> = 0.79), which captures the remaining variance by measuring how much of the substituent's electronic demand arrives at the attacking oxygen. The TS2-TS1 target exposes this asymmetry directly: the resonance shift between the two transition states is similar, so the variance captured by σ<sub>p</sub><sup>-H</sup> cancels out, leaving purely the oxygen-local variance that ρO_HOMO captures alone (Q<sup>2</sup> = 0.58).

For cross-path and product targets the reorganization spans both the resonance and oxygen environments. σ<sub>p</sub><sup>-H</sup> produces Q<sup>2</sup> < 0 because the substituent's push-pull stabilizes one resonance structure while the reaction requires the swap to the other form and oxygen-local delocalization and the two demands oppose. The target variance is dominated by the spatial shift of frontier orbital density between carbon and nitrogen — the pinnacle of what varies between the nitronate resonance structures. The descriptor ρC_LUMO→ρN_LUMO captures this specific variance, correlating strongly (r = 0.79) with the energy difference between the resonance structures. Therefore, the descriptor requirement is set by which component carries the target's variance: the resonance coordinate (σ<sub>p</sub><sup>-H</sup>), the oxygen-local coordinate (ρO_HOMO), or the structural clash between them (ρC_LUMO→ρN_LUMO). When comparing two completely distinct resting states (P1-P2), even this structural polarization fails, and the variance is best captured by the substituent's own frontier orbital (ρR_HOMO), marking the limit of this model.


# Substituent Variation in Ambident Reagents

The concept of structural changes leading to changes in PES and in experimental outcomes (i.e., stabilizing the localized "–" charge in a molecule by inserting the withdrawing R can stabilize it wrt its neutral neighbours) can be formalized. A specific directed substituent influence can lead to changes in experimental outcomes, with the resulting product ratio controlled either by the height of the barriers of by the stability of products:<br>
1. [rs<sub>a</sub>]-corresponding pathway is kinetically-controlled -> (dGa)<sub>a</sub> is decisive;
2. [rs<sub>a</sub>]-corresponding pathway is thermodynamically-controlled -> (dG)<sub>a</sub> is decisive.

Either of these values is a difference between energies of two states. We will call them targets and represent them as X_G_Y – X-state-referenced Gibbs Free Energy of Y state, meaning:<br>
**<p align='center'>X_G_Y = G(Y) – G(X)** <p align='center'>or</p>
**<p align='center'>X_E_Y = E(Y) – E(X)** for Electronic energies.</p>

Moreover, if two states are in equilibrium, then the relevant target is composite. For example, if P<sub>a</sub> and BP (branching point between two reactive paths, IM here)) are in equilibrium, then by Curtin–Hammett Principle:<br>
**<p align='center'>dGa = G(TS<sub>a</sub>) – MIN(G(BP), G(P<sub>a</sub>)))**</p>

Targets do not capture features of the reactive sites; they compare their expression between two states. Thus, consider the substituent R-dependent energy of state X:<br>

**<p align='center'>E(X; R) = c<sub>0</sub>_X + χ_X(R)**,</p>
where c<sub>0</sub> is a state-specific constant and χ_X is the substituent-response function of state X. The response can be decomposed:<br>
**<p align='center'>χ_X(R) = χ_X<sup>1</sup>(R) + χ_X<sup>2</sup>(R)**,</p>
which can be captured by different empirical descriptors:<br>
**<p align='center'>χ_X(R) = c<sub>1</sub>_X·σ(R) + c<sub>2</sub>_X·ρ<sub>site</sub>(R)**,</p>
where σ are Hammett Constants (here, the σ<sub>p</sub><sup>–H</sup> are used) and ρ<sub>site</sub> represents a site-projected density (e.g., the contribution of a specific reacting atom to the HOMO or LUMO). The coefficients c<sub>1</sub>, c<sub>2</sub> measure how susceptible the state X is to the context-independent substituent influence and the local reactive site changes, respectively.<br>

A target compares two states and therefore reports the difference between susceptibilities:<br>
**<p align='center'>X_E_Y(R) = E(Y; R) – E(X; R) =**<br>
**= (c<sub>0</sub>_Y – c<sub>0</sub>_X) + (c<sub>1</sub>_Y – c<sub>1</sub>_X)·σ(R) + (c<sub>2</sub>_Y – c<sub>2</sub>_X)·ρ<sub>site</sub>(R) =**<br>
**=Δc<sub>0</sub> + Δc<sub>1</sub>·σ(R) + Δc<sub>2</sub>·ρ<sub>site</sub>(R)**. </p>

The univariate statistical protocol exposes which component carries the target's variance, leading to three regimes:

1. Δc<sub>2</sub> ≈ 0 (C-attack baseline): Because R attaches at the pivot carbon, the C-attack reaction coordinate and the resonance coordinate are aligned. The target variance is fully captured by the context-independent parameter. Site-projected densities are invariant descriptors; they capture the same variance and offer no marginal improvement.

2. Δc<sub>1</sub> ≈ 0 Orthogonal variance (O-attack): The C=N bond can remain roughly intact while the O–C bond forms. The target variance has a component orthogonal to the σ<sub>p</sub><sup>-H</sup>-tracked coordinate, requiring local nucleophilicity (ρ<sub>O_HOMO</sub>) to capture the remaining variance.

3. Otherwise, Cross-path variance: When the reorganization spans both coordinates, σ<sub>p</sub><sup>-H</sup> produces Q² < 0. The variance is dominated by the spatial shift of frontier orbital density between carbon and nitrogen. The descriptor ρ<sub>C_LUMO</sub> → ρ<sub>N_LUMO</sub> captures this specific variance—it is the pinnacle of what varies between the nitronate resonance structures and correlates strongly (r = 0.79) with their energy difference E<sub>OU</sub>. When comparing two completely distinct resting states, even this fails, and the variance is best captured by the substituent's own frontier orbital (ρ<sub>R_HOMO</sub>).

Therefore, selectivity in ambident systems is determined by which component carries the target's variance, allowing a priori descriptor selection based on structural reorganization rather than exhaustive computational trials.

# Pipeline Description
1. Target computation<br>
The pipeline extracts data from the source files and applies the thermochemical correction to the Gibbs Free energies if GoodVibes2 is available. Since the relative energy characterizes not a single state but the difference between the analyzed and the reference states, the pipeline produces the full list of targets (targets.csv, header format: X_E/G_Y, where X–reference state, E/G–electronic or qhG (GoodVibes2) energy, Y–target state).<br>
# Targets
<br>
<p align='center'>
  <img src="assets/PES-1.png" alt="Alt text for accessibility" width="100%">
  <br>
  <sub>Figure 4. Potential energy surface of the studied ambident reactivity case. IM and P1 are in equilibrium at room temperature (conversion barrier does not exceed 15 kcal/mol), which reformulates the question of P1/P2 ratio to the question of the P1-->P2 reorganization feasibility (see [1] for the experimental evidence). TS2 corresponds to the rate-limiting transformation. Different styles of lines represent different substituents R, IM is taken as a reference state for relative energy calculations. Z=CO<sub>2</sub>Me, Ar=2-OMePh.
</p>
<br>
2. Descriptor computation <br>
   **Hammett Constants (σ<sub>p</sub><sup>–H</sup>)** <br>
   The pipeline controller module iterates through the primitives–modules responsible for descriptor computation. One of these primitives computes Hammett Constants σ<sub>p</sub><sup>-H</sup> based on the Gibbs Free energies of the phenol deprotonation reaction with different substituents in the para-position of the phenol: <br>
**<p align='center'>σ<sub>p</sub><sup>-H</sup> = (ΔG<sup>0</sup><sub>(PhOH_R)</sub> – ΔG<sup>0</sup><sub>(PhO_R<sup>–</sup>)</sub> – (ΔG<sup>0</sup><sub>(PhOH)</sub> – ΔG<sup>0</sup><sub>(PhO<sup>–</sup>)</sub>) / RTln(10)**</p>
The intermediate energies are printed to the Hammett_Constants_data.csv file.
    **HOMO-LUMO gap (E<sub>HL</sub>)** <br>
    Calculate_FMO module simply extracts the frontier orbital energies of the intermediate IM and computes the FMO energy gap. 
   
   **Sufficient Fragment Orbital Gap (E<sub>OU</sub>)** <br>
To compute site-projected densities (ρ<sub>O_HOMO</sub>, ρ<sub>C_LUMO</sub>, etc.) and the Sufficient Fragment Orbital Gap (E<sub>OU</sub>), the user must define the Sufficient Fragment first. In this work, the fragment includes both reactive sites and the substituent R, which captures the substituent response beyond the context-independent one characterized by Hammett Constants (σ<sub>p</sub><sup>-H</sup>). The resulting fragment (R-nitronate) preserves the information about both nucleophilic reactive sites and their relationship to the varying substituent. The procedure of MO selection is altered to prioritize the spatial similarity of the occupied and virtual orbitals in a set of substituents instead of the frontier orbital selection. This leads to some virtual orbitals being LUMO+1 instead of the usual LUMO, improving the selectivity of the extracted densities since the preservation of spatial uniformity across a substituent set is essential. The selection procedure is realized in the monalize module: MOs are chosen by pairwise comparison of their overlaps with the reference HOMO-LUMO pair of the R-nitronate, computed using the AO coefficient similarity for all atoms except the varying substituent's ones. R's are further iterated to maximize the cumulative overlap. HOMO-LUMO pair is chosen as first assumption but other pairs can be selected (by a change in project_configuration): however, other pairs may lead to the increase in cases of orbital ambiguity–the selected orbital yielding <0.05 (out of 2) difference from the second best choice.
<br>
<p align='center'>
  <img src="assets/FIG-EOU-EHL.png" alt="Alt text for accessibility" width="90%">
  <br>
  <sub>Figure 5. Comparison between the E<sub>OU</sub> and HOMO-LUMO gap (E<sub>HL</sub>): the relevant virtual MOs computed on the original IM system are shifted upward because of the pyridine's contribution. '*' highlights that in real systems the spatially uniform MO sets may diverge from frontier orbitals, which invokes the additional orbital selection operation.</sub>
</p>
<br>

3. Logical Gates 1<br>
To understand how substituent variation affects the targets, the logical gate operates using a univariate-first statistical protocol. Each target is first tested against each descriptor individually. Bivariate models are then computed as a diagnostic, but a bivariate model is only accepted as the winner if it improves the Leave-One-Out Q² by a margin of 0.20 over the best single descriptor. This threshold prevents overfitting and "Q-picking".

To prevent the model from simply measuring the same physical direction twice, a collinearity monitor is enforced. For example, ρ<sub>N_HOMO</sub> correlates with σ<sub>p</sub><sup>-H</sup> at R<sup>2</sup> ≈ 0.92 and is therefore excluded from the second-channel pool. Winning descriptors must map to the specific atoms undergoing bond-breaking/forming.

The pipeline assigns a set of diagnostic flags to each target based on the performance of σ<sub>p</sub><sup>-H</sup>
​and the winning descriptor:

* `SIGMA_RESOLVED`: σ<sub>p</sub><sup>-H</sup> alone yields Q<sup>2</sup> ≥ 0.5.
* `SIGMA_PARTIAL`: σ<sub>p</sub><sup>-H</sup> alone yields 0.3 ≤ Q<sup>2</sup> < 0.5.
* `SIGMA_INVERTED`: σ<sub>p</sub><sup>-H</sup> is anti-informative (Q<sup>2</sup> < 0), but a site-projected density (or accepted pair) resolves the target (Q<sup>2</sup> ≥ 0.5).
* `SIGMA_INVERTED_PARTIAL`: σ<sub>p</sub><sup>-H</sup> is anti-informative (Q<sup>2</sup> < 0), and the best model yields 0.35 ≤ Q² < 0.5.
* `SIGMA_WEAK`: σ<sub>p</sub><sup>-H</sup> is positive but uninformative (0 ≤ Q<sup>2</sup> < 0.3).
* `SITE_DENSITY_RESOLVED`: The winning single descriptor is a site-projected density, and Q<sup>2</sup> ≥ 0.5.
* `SITE_DENSITY_PARTIAL`: The winning single descriptor is a site-projected density, and 0.35 ≤ Q<sup>2</sup> < 0.5.
* `UNRESOLVED`: The best model (single or accepted pair) yields Q<sup>2</sup> < 0.5.

The detailed report is printed to gate_stage_1_report.txt. Additional plots can be found in generated 'figures' folder.

[1] [Pyridinium Ylides & Nitrostilbenes cyclizations, preprint](https://www.researchgate.net/publication/403327441_Nonpolar_Resonance_Controls_Polar_Cycloadditions_through_Transient_Electromeric_Charge_Redistribution)














