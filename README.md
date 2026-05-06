# MPM — EHCVM Sénégal 2018

Application de la mesure multidimensionnelle de la pauvreté (Banque mondiale, 2018) à l'EHCVM Sénégal 2018.

**Auteur :** Adoumbaye Madjya — ISE3, ENSAE Pierre Ndiaye.

## Contenu

- `base_ehcvm/` : microdonnées EHCVM Sénégal 2018 (`*.dta`).
- `mpm_ehcvm2018.do` : do-file Stata de calcul des indices MPM (Alkire-Foster).
- `comparaison_matam_diourbel.do` : analyse FGT, dominance stochastique, courbes Lorenz/TIP.
- `ARTICLE/` : article LaTeX (3 pages, 2 colonnes A4).
- `sorties/` : résultats produits par les do-files (ignoré par git).

## Utilisation rapide

Le do-file `mpm_ehcvm2018.do` charge les données **directement depuis GitHub**. Aucune copie locale n'est nécessaire :

```stata
do mpm_ehcvm2018.do
```

Pour basculer en mode local, modifier la ligne `global SOURCE "github"` en `global SOURCE "local"` et adapter `global root`.

## Méthode

Six indicateurs en trois dimensions équipondérées :
- Monétaire (1/3) : consommation/tête < 3 USD PPA/jour ;
- Éducation (2 × 1/6) : enfants 6–14 OOS ; aucun adulte ayant achevé le primaire ;
- Infrastructure (3 × 1/9) : eau, assainissement, électricité.

Seuil de pauvreté multidim. : k = 1/3. Indices : H, A, M0 = H × A.

## Référence

Alkire, S., Foster, J. (2011). *Counting and Multidimensional Poverty Measurement.* JPubE 95(7-8).

World Bank (2018). *Poverty and Shared Prosperity 2018: Piecing Together the Poverty Puzzle.*
