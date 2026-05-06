*===============================================================================
* COMPARAISON DE LA PAUVRETE : MATAM vs DIOURBEL
* Donnees : EHCVM Senegal 2018 (welfare_TP_ISE2.dta)
* Objet   : Statistiques FGT, courbes TIP, dominance stochastique (1er, 2nd, 3e ordre)
*           et pauvrete dynamique (chronique / transitoire / vulnerabilite, stress test)
* Auteur  : Adoumbaye M
*===============================================================================

clear all
set more off
capture log close
version 16

* --- A adapter -----------------------------------------------------------------
global root  "C:/Users/MBAYE/OneDrive/Bureau/ISE3/eco pauvréte"
global data  "$root/base ehcvm"
global out   "$root/sorties"
cap mkdir "$out"
log using "$out/comparaison_matam_diourbel.smcl", replace

* Installer si besoin les modules de dominance / pauvrete
cap which glcurve
if _rc ssc install glcurve, replace
cap which dominance
* (DASP est l'ideal mais pas sur SSC; on programme la dominance "a la main")

*===============================================================================
* 1. CHARGEMENT ET PREPARATION
*===============================================================================
use "$data/welfare_TP_ISE2.dta", clear

* Codes region EHCVM SEN 2018 :
* 1 Dakar  2 Ziguinchor 3 Diourbel 4 Saint-Louis 5 Tambacounda 6 Kaolack
* 7 Thies  8 Louga      9 Fatick   10 Kolda      11 Matam     12 Kaffrine
* 13 Kedougou 14 Sedhiou
label define lreg 3 "Diourbel" 11 "Matam", modify
label values region lreg

* Bien-etre reel par tete (deflate spatial et temporel)
gen double y_real = pcexp / (def_spa * def_temp)
label var y_real "Consommation reelle par tete (FCFA/an)"

* Seuil de pauvrete reel (constant apres deflation)
gen double z = zref
label var z "Seuil de pauvrete (FCFA/an, reel)"

* Poids menage * taille = poids individu (analyse au niveau individu)
gen double w_ind = hhweight * hhsize
label var w_ind "Poids individu (hhweight * hhsize)"

* Sous-echantillon Matam + Diourbel
keep if inlist(region, 3, 11)
tab region, m

* Statut de pauvrete et categories dynamiques (cross-section)
gen byte poor      = (y_real <  z)            if !mi(y_real)
gen byte nearpoor  = (y_real >= z & y_real < 1.2*z) if !mi(y_real)
gen byte nonpoor   = (y_real >= 1.2*z)        if !mi(y_real)
label var poor     "Pauvre (c<z)"
label var nearpoor "Vulnerable / near-poor (z =< c < 1.2 z)"
label var nonpoor  "Non pauvre (c >= 1.2 z)"

* Indicateurs FGT (ponderes individu)
gen double gap   = max((z - y_real)/z, 0)
gen double fgt0  = (y_real < z)
gen double fgt1  = gap
gen double fgt2  = gap^2

*===============================================================================
* 2. STATISTIQUES DESCRIPTIVES PAR REGION
*===============================================================================
estpost tabstat y_real [aw=w_ind], by(region) ///
    statistics(mean p50 p25 p75 sd) columns(statistics)
* (sans estout, on passe par summarize ci-dessous)

bys region: summarize y_real [aw=w_ind], detail

* FGT0 / FGT1 / FGT2 par region
foreach r in 3 11 {
    di _newline as txt "=== Region " `r' " ==="
    summarize fgt0 fgt1 fgt2 [aw=w_ind] if region==`r'
}

* Test d'egalite des incidences (regression simple avec poids)
svyset grappe [pweight=w_ind], strata(region) singleunit(centered)
svy: mean fgt0, over(region)
lincom _b[c.fgt0@11.region] - _b[c.fgt0@3.region]   // diff incidence Matam - Diourbel
svy: mean fgt1, over(region)
lincom _b[c.fgt1@11.region] - _b[c.fgt1@3.region]
svy: mean fgt2, over(region)
lincom _b[c.fgt2@11.region] - _b[c.fgt2@3.region]

*===============================================================================
* 3. DOMINANCE STOCHASTIQUE (1er, 2nd, 3e ordre)
*===============================================================================
* Idee : tracer F_A(y) et F_B(y), puis leurs integrales successives, sur une
* grille commune de y, pour Matam (A) et Diourbel (B).
*  - Ordre 1 : F_A(y) <= F_B(y) pour tout y  =>  A domine B (moins pauvre)
*  - Ordre 2 : integrale de F (deficit cumule) - utile si les courbes F se croisent
*  - Ordre 3 : integrale de l'integrale - critere transferts sensibles aux bas revenus
*
* On compare jusqu'a y_max = 2*z (zone pertinente pour la pauvrete).

preserve
    keep region y_real w_ind z
    keep if !mi(y_real)

    * Grille de 200 points entre min et 2*z
    quietly summarize z, meanonly
    local zval = r(mean)
    local ymax = 2*`zval'
    quietly summarize y_real, meanonly
    local ymin = r(min)

    tempname GM
    postfile `GM' double y double F_diourbel double F_matam double S_diourbel ///
                  double S_matam double T_diourbel double T_matam ///
                  using "$out/dominance_grid.dta", replace

    local N = 200
    local step = (`ymax' - `ymin')/(`N'-1)

    * On prepare les vecteurs cumulatifs
    local SD = 0
    local SM = 0
    local TD = 0
    local TM = 0
    local prev = `ymin'

    forvalues i = 1/`N' {
        local y = `ymin' + (`i'-1)*`step'

        * F(y) pondere
        quietly summarize w_ind if region==3  & y_real <= `y'
        local numD = r(sum)
        quietly summarize w_ind if region==3
        local denD = r(sum)
        local FD = cond(`denD'>0, `numD'/`denD', .)

        quietly summarize w_ind if region==11 & y_real <= `y'
        local numM = r(sum)
        quietly summarize w_ind if region==11
        local denM = r(sum)
        local FM = cond(`denM'>0, `numM'/`denM', .)

        * Integrales par trapezes (ordre 2 et 3)
        if `i' > 1 {
            local dx = `y' - `prev'
            local SD = `SD' + 0.5*`dx'*(`FD' + `FD_prev')
            local SM = `SM' + 0.5*`dx'*(`FM' + `FM_prev')
            local TD = `TD' + 0.5*`dx'*(`SD' + `SD_prev')
            local TM = `TM' + 0.5*`dx'*(`SM' + `SM_prev')
        }
        post `GM' (`y') (`FD') (`FM') (`SD') (`SM') (`TD') (`TM')

        local FD_prev = `FD'
        local FM_prev = `FM'
        local SD_prev = `SD'
        local SM_prev = `SM'
        local prev    = `y'
    }
    postclose `GM'
restore

* Trace les courbes
preserve
    use "$out/dominance_grid.dta", clear

    * Ordre 1 : CDF
    twoway (line F_diourbel y, lcolor(red)  lpattern(solid)) ///
           (line F_matam    y, lcolor(blue) lpattern(solid)), ///
        xline(`=333440.5', lcolor(gs10) lpattern(dot))               ///
        title("Dominance stochastique d'ordre 1 (CDF)")              ///
        ytitle("F(y) = Pr(consommation <= y)") xtitle("y (FCFA/an)") ///
        legend(order(1 "Diourbel" 2 "Matam"))                        ///
        name(d1, replace)
    graph export "$out/dominance_ordre1.png", replace width(1200)

    * Ordre 2 : integrale de F (courbe de deficit / TIP-like)
    twoway (line S_diourbel y, lcolor(red))                          ///
           (line S_matam    y, lcolor(blue)),                        ///
        title("Dominance stochastique d'ordre 2")                    ///
        ytitle("Integrale de F(y)") xtitle("y (FCFA/an)")            ///
        legend(order(1 "Diourbel" 2 "Matam"))                        ///
        name(d2, replace)
    graph export "$out/dominance_ordre2.png", replace width(1200)

    * Ordre 3
    twoway (line T_diourbel y, lcolor(red))                          ///
           (line T_matam    y, lcolor(blue)),                        ///
        title("Dominance stochastique d'ordre 3")                    ///
        ytitle("Double integrale de F(y)") xtitle("y (FCFA/an)")     ///
        legend(order(1 "Diourbel" 2 "Matam"))                        ///
        name(d3, replace)
    graph export "$out/dominance_ordre3.png", replace width(1200)

    * Diagnostic numerique : signe systematique de la difference ?
    gen double diff1 = F_matam - F_diourbel
    gen double diff2 = S_matam - S_diourbel
    gen double diff3 = T_matam - T_diourbel

    foreach k in 1 2 3 {
        quietly count if diff`k' >= 0
        local pos = r(N)
        quietly count if diff`k' <= 0
        local neg = r(N)
        quietly count
        local tot = r(N)
        di as txt "Ordre `k' : diff(M-D) >=0 sur " `pos' "/" `tot' ///
                  "  ;  <=0 sur " `neg' "/" `tot'
        di as txt " -> si tous >=0 : Diourbel domine Matam (Diourbel moins pauvre)"
        di as txt " -> si tous <=0 : Matam   domine Diourbel"
    }
restore

*===============================================================================
* 4. COURBES DE LORENZ ET DE PAUVRETE GENERALISEE (TIP / glcurve)
*===============================================================================
* Lorenz par region
glcurve y_real [aw=w_ind] if region==3,  pvar(p_d) glvar(L_d) lorenz nograph
glcurve y_real [aw=w_ind] if region==11, pvar(p_m) glvar(L_m) lorenz nograph

twoway (line L_d p_d, sort lcolor(red))                         ///
       (line L_m p_m, sort lcolor(blue))                        ///
       (function y=x, range(0 1) lcolor(gs10) lpattern(dot)),   ///
    title("Courbes de Lorenz") ytitle("Part cumulee de la consommation") ///
    xtitle("Part cumulee de la population") ///
    legend(order(1 "Diourbel" 2 "Matam" 3 "45 deg"))            ///
    name(lor, replace)
graph export "$out/lorenz.png", replace width(1200)

* Courbe TIP (Three I's of Poverty) : axes (part cumulee de pauvres, ecart cumule)
preserve
    keep if !mi(y_real)
    gsort region -gap
    by region: gen double cumw = sum(w_ind)
    by region: egen double totw = total(w_ind)
    gen double p = cumw/totw
    by region: gen double cumgap = sum(gap*w_ind)/totw
    twoway (line cumgap p if region==3,  sort lcolor(red))  ///
           (line cumgap p if region==11, sort lcolor(blue)), ///
        title("Courbe TIP (Three I's of Poverty)") ///
        ytitle("Ecart de pauvrete cumule (en parts de z)") ///
        xtitle("Part cumulee de la population (du plus pauvre au moins)") ///
        legend(order(1 "Diourbel" 2 "Matam"))                    ///
        name(tip, replace)
    graph export "$out/tip.png", replace width(1200)
restore

*===============================================================================
* 5. PAUVRETE DYNAMIQUE EN COUPE : CHRONIQUE / TRANSITOIRE / VULNERABILITE
*    EHCVM 2018 = enquete transversale -> on approxime via :
*       - "structurel/chronique"  : pauvre ET caracteristiques de fragilite
*                                   durables (faible educ, rural, taille elevee...)
*       - "transitoire"           : pauvre sans ces caracteristiques
*       - "vulnerable"            : non pauvre mais near-poor (z <= c < 1.2 z)
*    Puis on fait un "stress test" : choc -10% sur la consommation.
*===============================================================================
* Indice de fragilite simple (somme de marqueurs structurels)
gen byte frag_educ = inlist(heduc, 0, 1)            // pas/peu d'education chef
gen byte frag_rur  = (rural==1)
gen byte frag_size = (hhsize >= 8)
gen byte frag_dep  = (under18 + old)/hhsize >= 0.5  // forte dependance
gen byte frag_act  = !inlist(hactiv12m, 1)          // chef pas en emploi 12m
egen byte fragility = rowtotal(frag_educ frag_rur frag_size frag_dep frag_act)
label var fragility "Indice de fragilite (0-5)"

* Categorisation dynamique (proxy)
gen str10 dyn_cat = ""
replace dyn_cat = "Chronique"   if poor==1 & fragility >= 3
replace dyn_cat = "Transitoire" if poor==1 & fragility <  3
replace dyn_cat = "Vulnerable"  if poor==0 & nearpoor==1
replace dyn_cat = "Non pauvre"  if nonpoor==1
label var dyn_cat "Categorie de pauvrete dynamique (proxy transversal)"

tab dyn_cat region [aw=w_ind], col

* Stress test : choc -10% sur la consommation -> qui bascule ?
gen double y_choc = 0.90 * y_real
gen byte poor_choc = (y_choc < z)
gen byte basculant = (poor==0 & poor_choc==1)
label var basculant "Bascule sous le seuil apres choc -10%"

tab region basculant [aw=w_ind], row
tab region poor      [aw=w_ind], row
tab region poor_choc [aw=w_ind], row

* Choc alimentaire : +15% sur le prix de l'alimentation
* (equivalent : consommation reelle baisse de la part alimentaire * 0.15)
gen double share_ali = dali / dtot
gen double y_choc_ali = y_real * (1 - 0.15*share_ali)
gen byte poor_choc_ali = (y_choc_ali < z)
tab region poor_choc_ali [aw=w_ind], row

*===============================================================================
* 6. SYNTHESE
*===============================================================================
di _newline(2) as res "=============================================="
di              as res "  SYNTHESE COMPARATIVE MATAM vs DIOURBEL"
di              as res "=============================================="
foreach r in 3 11 {
    quietly summarize fgt0 [aw=w_ind] if region==`r'
    local p0 = r(mean)
    quietly summarize fgt1 [aw=w_ind] if region==`r'
    local p1 = r(mean)
    quietly summarize fgt2 [aw=w_ind] if region==`r'
    local p2 = r(mean)
    local nom : label lreg `r'
    di as txt "`nom' : P0=" %6.3f `p0' "  P1=" %6.3f `p1' "  P2=" %6.3f `p2'
}

log close
*===============================================================================
* FIN
*===============================================================================
