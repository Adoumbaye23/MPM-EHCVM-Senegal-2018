*===============================================================================
* PAUVRETE MULTIDIMENSIONNELLE (MPM) - METHODE BANQUE MONDIALE (2018)
* Donnees : EHCVM Senegal 2018
* Reference : World Bank, "Multidimensional Poverty Measure" (2018)
*   Dimensions :
*     - Monetaire           (poids 1/3) : conso/tete < 3 USD PPA/jour
*     - Education           (poids 2/6) : 1/6 enfants non scolarises
*                                         1/6 aucun adulte ayant termine le primaire
*     - Infrastructure      (poids 3/9) : 1/9 eau, 1/9 assainissement, 1/9 electricite
*   Seuil de pauvrete multidim. : MPM_i >= 1/3 (k = 1/3)
*   Indices : H (incidence), A (intensite | pauvres), M0 = H * A (Alkire-Foster)
*-------------------------------------------------------------------------------
* Auteur : Adoumbaye M.
*===============================================================================

clear all
set more off
capture log close
version 16

*------------------------------- Parametres ------------------------------------
* Source des donnees : "github" (par defaut, pas besoin de copie locale) ou "local"
global SOURCE "github"

if "$SOURCE" == "github" {
    * URL "raw" du dossier base_ehcvm sur le depot GitHub d'Adoumbaye Madjya
    global data  "https://raw.githubusercontent.com/Adoumbaye23/MPM-EHCVM-Senegal-2018/main/base_ehcvm"
    global root  "`c(pwd)'"
}
else {
    global root  "C:/Users/MBAYE/OneDrive/Bureau/ISE3/eco pauvréte"
    global data  "$root/base_ehcvm"
}
global out   "$root/sorties"
cap mkdir "$out"

* Facteur de conversion PPA 2017 - Senegal : ~ 215.6 FCFA pour 1 $ PPA
* (World Bank, ICP 2017). A ajuster si autre annee PPA.
local ppp_2017 = 215.6
* Seuil monetaire = 3 USD/jour PPA en FCFA/an
local z_money = 3 * 365 * `ppp_2017'    // ~ 236 082 FCFA/an

* Seuil de privation k (cutoff Alkire-Foster). 1/3 = standard MPM
local k = 1/3

log using "$out/mpm_ehcvm2018.smcl", replace

*===============================================================================
* 1. PREPARATION DES INDICATEURS DE PRIVATION AU NIVEAU MENAGE
*===============================================================================

*--- 1.a Indicateurs education calcules a partir du fichier individu ----------
use "$data/ehcvm_individu_SEN2018.dta", clear
keep if resid==1                          // residents seulement

* Enfant en age scolaire (jusqu'au grade 8 ~ 6-14 ans) non scolarise
* scol = freq. ecole 2017/18
gen byte child614   = inrange(age, 6, 14)
gen byte child_oos  = (child614==1 & scol==0)

* Adulte ayant termine au moins le primaire
* educ_hi (educl) : 0 sans niv., 1 prescolaire, 2 primaire, 3 moyen, 4 secondaire, 5 sup
gen byte adult15        = (age>=15)
gen byte adult_primOK   = (adult15==1 & educ_hi>=2 & !mi(educ_hi))

collapse (max) anychild_oos = child_oos      ///
         (max) anyadult_prim = adult_primOK  ///
         (sum) n_child614 = child614         ///
         (sum) n_adult15  = adult15,         ///
         by(hhid)

* Privation 1 (education enfants) : au moins un enfant 6-14 non scolarise
* (= 0 si menage sans enfant 6-14, par convention non prive)
gen byte d_educ_child = (anychild_oos==1) if !mi(anychild_oos)
replace  d_educ_child = 0 if n_child614==0

* Privation 2 (education adultes) : aucun adulte ayant termine le primaire
gen byte d_educ_adult = (anyadult_prim==0) if !mi(anyadult_prim)
replace  d_educ_adult = 0 if n_adult15==0   // menage sans adulte (rare) -> non prive

label var d_educ_child "Privation : >=1 enfant 6-14 hors ecole"
label var d_educ_adult "Privation : aucun adulte ayant acheve le primaire"

tempfile educ_hh
save `educ_hh'

*--- 1.b Indicateurs infrastructure depuis le fichier menage ------------------
use "$data/ehcvm_menage_SEN2018.dta", clear

* Eau potable : privation si l'eau n'est pas amelioree dans AU MOINS une saison
* (saison seche OU saison des pluies).
gen byte d_water = (eauboi_ss==0 | eauboi_sp==0) if !mi(eauboi_ss) & !mi(eauboi_sp)
label var d_water "Privation : eau non amelioree dans au moins une saison"

* Assainissement : privation si l'un des marqueurs est defaillant
*   toilet  = 1 toilettes saines
*   eva_toi = 1 excrements evacues sainement
*   eva_eau = 1 eaux usees evacuees sainement
*   ordure  = 1 dechets evacues sainement
gen byte d_sanit = (toilet==0 | eva_toi==0 | eva_eau==0 | ordure==0) ///
    if !mi(toilet) & !mi(eva_toi) & !mi(eva_eau) & !mi(ordure)
label var d_sanit "Privation : assainissement/dechets defaillants"

* Electricite : utilise reseau OU systeme solaire/groupe -> non prive.
gen byte has_elec  = (elec_ur==1 | elec_ua==1)
gen byte d_elec    = (has_elec==0)
label var d_elec   "Privation : pas d'acces a l'electricite"

keep hhid d_water d_sanit d_elec
tempfile infra_hh
save `infra_hh'

*--- 1.c Bien-etre monetaire depuis le fichier welfare ------------------------
use "$data/welfare_TP_ISE2.dta", clear

* Conso reelle / tete (deflate spatial et temporel)
gen double y_real = pcexp / (def_spa * def_temp)
label var y_real "Conso reelle par tete (FCFA/an)"

* Privation monetaire : y_real < seuil 3 USD PPA / jour
gen byte d_money = (y_real < `z_money') if !mi(y_real)
label var d_money "Privation : conso < 3 USD PPA/jour"

* Poids individu pour analyses ponderees au niveau personne
gen double w_ind = hhweight * hhsize
label var w_ind "Poids individu"

merge 1:1 hhid using `educ_hh',  nogen keep(master match)
merge 1:1 hhid using `infra_hh', nogen keep(master match)

*===============================================================================
* 2. CALCUL DE L'INDICE MPM (ALKIRE-FOSTER)
*===============================================================================

* Score de privation pondere c_i  (somme des privations * poids dimensionnels)
gen double c_i = (1/3)*d_money + (1/6)*d_educ_child + (1/6)*d_educ_adult ///
               + (1/9)*d_water + (1/9)*d_sanit + (1/9)*d_elec
label var c_i "Score de privation pondere (0-1)"

* Identification : pauvre multidim. si c_i >= k
gen byte poor_mpm = (c_i >= `k') if !mi(c_i)
label var poor_mpm "Pauvre multidimensionnel (c_i >= 1/3)"

* Score censure : c_i si pauvre, 0 sinon (Alkire-Foster)
gen double c_i_cens = c_i*poor_mpm

*===============================================================================
* 3. INDICES NATIONAUX
*===============================================================================
di _newline as res "================================================="
di           as res "  PAUVRETE MULTIDIMENSIONNELLE - SENEGAL 2018"
di           as res "================================================="

* H : incidence (% de personnes pauvres multidim.)
quietly summarize poor_mpm [aw=w_ind]
local H = r(mean)
di as txt "H (incidence)            = " %6.4f `H'

* A : intensite moyenne parmi les pauvres
quietly summarize c_i [aw=w_ind] if poor_mpm==1
local A = r(mean)
di as txt "A (intensite | pauvres)  = " %6.4f `A'

* M0 = H * A (Adjusted Headcount Ratio)
local M0 = `H' * `A'
di as txt "M0 = H * A               = " %6.4f `M0'

* Verification : M0 = moyenne ponderee de c_i_cens
quietly summarize c_i_cens [aw=w_ind]
di as txt "M0 (verif via c_cens)    = " %6.4f r(mean)

*===============================================================================
* 4. CONTRIBUTION DE CHAQUE INDICATEUR A M0
*===============================================================================
* Contribution indicateur j = w_j * (taux de privation censure_j) / M0
di _newline as txt "--- Contribution des indicateurs a M0 (en %) ---"
foreach v of varlist d_money d_educ_child d_educ_adult d_water d_sanit d_elec {
    gen double `v'_c = `v'*poor_mpm
}
local wnames "d_money:1/3 d_educ_child:1/6 d_educ_adult:1/6 d_water:1/9 d_sanit:1/9 d_elec:1/9"
foreach pair of local wnames {
    local v : word 1 of `=subinstr("`pair'",":"," ",1)'
    local w : word 2 of `=subinstr("`pair'",":"," ",1)'
    quietly summarize `v'_c [aw=w_ind]
    local hj = r(mean)
    local contrib = (`w')*`hj'/`M0'*100
    di as txt _col(2) "`v'" _col(20) " w=`w'  taux censure=" %6.4f `hj' ///
                       "  contribution = " %5.1f `contrib' " %"
}

*===============================================================================
* 5. DECOMPOSITION PAR REGION ET PAR MILIEU
*===============================================================================
label define lreg 1 "Dakar" 2 "Ziguinchor" 3 "Diourbel" 4 "Saint-Louis" ///
    5 "Tambacounda" 6 "Kaolack" 7 "Thies" 8 "Louga" 9 "Fatick" 10 "Kolda" ///
    11 "Matam" 12 "Kaffrine" 13 "Kedougou" 14 "Sedhiou", modify
label values region lreg

di _newline as res "--- M0, H, A par region ---"
di as txt "Region                      H        A        M0"
levelsof region, local(regs)
foreach r of local regs {
    quietly summarize poor_mpm [aw=w_ind] if region==`r'
    local Hr = r(mean)
    quietly summarize c_i [aw=w_ind] if region==`r' & poor_mpm==1
    local Ar = cond(r(N)>0, r(mean), .)
    local M0r = `Hr' * cond(mi(`Ar'), 0, `Ar')
    local nom : label lreg `r'
    di as txt %-22s "`nom'" "  " %6.4f `Hr' "  " %6.4f `Ar' "  " %6.4f `M0r'
}

di _newline as res "--- M0, H par milieu (1=urbain, 2=rural) ---"
forvalues m = 1/2 {
    quietly summarize poor_mpm [aw=w_ind] if milieu==`m'
    local Hm = r(mean)
    quietly summarize c_i [aw=w_ind] if milieu==`m' & poor_mpm==1
    local Am = cond(r(N)>0, r(mean), .)
    di as txt "Milieu " `m' " : H=" %6.4f `Hm' "  A=" %6.4f `Am' "  M0=" %6.4f `Hm'*`Am'
}

*===============================================================================
* 6. CHEVAUCHEMENT MONETAIRE / MULTIDIMENSIONNEL
*===============================================================================
gen byte poor_mon = d_money
label var poor_mon "Pauvre monetaire (3 USD PPA/jour)"

di _newline as res "--- Chevauchement pauvrete monetaire / multidim. ---"
tab poor_mon poor_mpm [aw=w_ind], cell

*===============================================================================
* 7. EXPORT DES RESULTATS
*===============================================================================
preserve
    keep hhid region milieu hhweight hhsize w_ind y_real ///
         d_money d_educ_child d_educ_adult d_water d_sanit d_elec ///
         c_i poor_mpm poor_mon
    save "$out/mpm_indicateurs_menage.dta", replace
restore

* Tableau synthese par region en CSV
preserve
    collapse (mean) H = poor_mpm                                  ///
             (mean) tx_money = d_money tx_educ_child = d_educ_child ///
             tx_educ_adult = d_educ_adult tx_water = d_water       ///
             tx_sanit = d_sanit tx_elec = d_elec                   ///
             [aw=w_ind], by(region)
    label values region lreg
    export delimited using "$out/mpm_par_region.csv", replace
restore

log close
*===============================================================================
* FIN
*===============================================================================
