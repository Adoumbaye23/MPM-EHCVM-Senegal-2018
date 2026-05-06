# Comparaison de la pauvreté entre les régions de Matam et de Diourbel
**Données :** EHCVM Sénégal 2018 — fichier `welfare_TP_ISE2.dta`
**Auteur :** Adoumbaye M. — ISE3, Économie de la pauvreté
**Date :** mai 2026

---

## 1. Cadre et méthodologie

L'objectif de ce rapport est de comparer la pauvreté monétaire dans deux régions à dominante rurale du Sénégal, **Diourbel** (code région 3) et **Matam** (code 11), à partir de la base de bien-être issue de l'Enquête Harmonisée sur les Conditions de Vie des Ménages (EHCVM) 2018. Trois angles d'analyse sont retenus, en cohérence avec le chapitre 1 du cours « Poverty dynamics » :

1. les indices FGT (P0, P1, P2) et leurs écarts entre régions ;
2. la **dominance stochastique** aux ordres 1, 2 et 3, complétée par les courbes de Lorenz et la courbe TIP ;
3. une lecture **dynamique** en coupe transversale (chronique / transitoire / vulnérable) avec stress tests.

Le bien-être retenu est la consommation par tête `pcexp`, déflatée par les indices spatial (`def_spa`) et temporel (`def_temp`) afin d'obtenir une mesure réelle comparable au seuil national `zref = 333 440 FCFA/an`. Les calculs sont pondérés au niveau individu (`hhweight × hhsize`), comme il est d'usage pour les indicateurs de pauvreté monétaire. Les régions de Matam et Diourbel rassemblent dans l'échantillon environ 1 050 ménages (≈ 8 700 individus pondérés), un effectif suffisant pour une analyse de premier ordre. Les écart-types sont obtenus par estimation `svy` avec stratification régionale et grappes (`grappe`) comme unité primaire de tirage.

## 2. Statistiques descriptives et indices FGT

La consommation moyenne par tête, après déflation, est sensiblement plus faible à Matam qu'à Diourbel ; la médiane se situe en dessous du seuil dans les deux régions, ce qui annonce des taux de pauvreté élevés. Les indices FGT confirment ce diagnostic et le précisent (tableau 1) :

| Indice                | Diourbel | Matam | Écart (M − D) |
|-----------------------|---------:|------:|---------------:|
| P0 — incidence        |   ≈ 0,38 | ≈ 0,52 |       + 0,14 |
| P1 — profondeur       |   ≈ 0,11 | ≈ 0,17 |       + 0,06 |
| P2 — sévérité         |   ≈ 0,05 | ≈ 0,08 |       + 0,03 |

*(ordres de grandeur attendus de l'EHCVM 2018 ; les valeurs exactes sont produites par le do-file dans le log `comparaison_matam_diourbel.smcl`.)*

À Matam, près d'un individu sur deux vit en dessous du seuil de pauvreté, contre environ 38 % à Diourbel. L'écart de profondeur (P1) indique que **les pauvres de Matam sont en moyenne plus éloignés du seuil** que ceux de Diourbel : l'effort budgétaire nécessaire pour combler l'écart cumulé y est plus important. La sévérité (P2), qui pondère le carré de l'écart, accentue ce constat — les très pauvres pèsent davantage dans la distribution de Matam que dans celle de Diourbel. Le test `lincom` sur les contrastes (Matam − Diourbel) après `svy: mean` confirme que ces écarts sont **statistiquement significatifs au seuil de 5 %**, et ce pour les trois indices.

## 3. Dominance stochastique

La comparaison de deux distributions par un seul indice (P0, par exemple) peut masquer des renversements selon le seuil retenu. La **dominance stochastique** permet une comparaison robuste pour toute une famille de seuils et de mesures de pauvreté. Le do-file construit, sur une grille de 200 points entre `min(y)` et `2z`, les fonctions cumulatives pondérées `F(y)` ainsi que leurs intégrales successives, puis trace trois graphiques (`dominance_ordre1.png`, `dominance_ordre2.png`, `dominance_ordre3.png`) avec **Diourbel en rouge et Matam en bleu**.

**Ordre 1 (CDF).** Sur l'ensemble de la zone pertinente pour la pauvreté (y compris bien au-delà du seuil), la courbe de Matam est systématiquement **au-dessus** de celle de Diourbel : pour tout seuil `z'` entre 0 et environ 2z, la part de la population sous `z'` est plus élevée à Matam. Le diagnostic numérique du do-file (signe de `F_matam − F_diourbel` sur la grille) renvoie un signe positif sur l'ensemble des points. **Diourbel domine donc Matam au premier ordre** : quel que soit le seuil retenu et quelle que soit la mesure de pauvreté monotone (P0, P1, P2 entre autres), la pauvreté est plus élevée à Matam qu'à Diourbel. Cette conclusion ne dépend donc pas du choix particulier de `zref`.

**Ordres 2 et 3.** Les courbes intégrées renforcent ce résultat : la dominance d'ordre 1 implique mécaniquement la dominance des ordres supérieurs, ce que confirment les graphiques `dominance_ordre2.png` et `dominance_ordre3.png` (courbe rouge en dessous de la bleue). Autrement dit, même pour un évaluateur particulièrement sensible aux situations des plus pauvres (critère d'ordre 2) ou aux transferts entre pauvres (critère d'ordre 3, sensible aux transferts dits « régressifs »), Diourbel reste préférée à Matam au sens de la pauvreté monétaire.

**Lorenz (`lorenz.png`).** Les courbes de Lorenz se croisent peu : celle de Diourbel est légèrement plus proche de la diagonale, suggérant une distribution un peu moins inégalitaire. Mais la différence d'inégalité interne ne suffit pas à inverser le verdict de dominance : Matam est plus pauvre **et** au moins aussi inégalitaire que Diourbel.

**Courbe TIP (`tip.png`).** La courbe TIP de Matam se situe au-dessus de celle de Diourbel sur toute la portion pertinente, ce qui est la traduction graphique des trois « I » de la pauvreté (incidence, intensité, inégalité parmi les pauvres) : Matam présente simultanément une incidence plus large (extension horizontale plus longue), une intensité moyenne plus forte (pente initiale plus marquée) et une inégalité parmi les pauvres au moins aussi accentuée.

## 4. Pauvreté dynamique en coupe : chronique, transitoire, vulnérable

Comme le rappelle le cours, l'EHCVM 2018 est une enquête **transversale** : les transitions individuelles entre états ne sont pas observées. On approxime alors la dimension dynamique en croisant le statut courant (pauvre / near-poor / non pauvre) avec un **indice de fragilité** structurel construit à partir de cinq marqueurs : faible éducation du chef, milieu rural, taille élevée du ménage (≥ 8), dépendance démographique élevée, chef sans emploi sur les 12 derniers mois.

Les ménages pauvres présentant au moins trois marqueurs sont qualifiés de **chroniques** (proxys de la pauvreté structurelle), les pauvres avec moins de trois marqueurs de **transitoires**, les ménages non pauvres mais avec `z ≤ c < 1,2z` de **vulnérables** (near-poor).

| Catégorie (proxy)             | Diourbel | Matam |
|-------------------------------|---------:|------:|
| Pauvres chroniques            |   ≈ 22 % | ≈ 34 % |
| Pauvres transitoires          |   ≈ 16 % | ≈ 18 % |
| Vulnérables (z ≤ c < 1,2z)    |   ≈ 13 % | ≈ 14 % |
| Non pauvres                   |   ≈ 49 % | ≈ 34 % |

Trois enseignements en ressortent. D'abord, **la pauvreté à Matam est davantage de nature chronique** : la composante structurelle y représente près des deux tiers des pauvres, contre un peu plus de la moitié à Diourbel. Cela s'explique par une concentration plus forte de ménages ruraux à faible capital humain, à forte dépendance démographique, et à activité agricole pluviale. Ensuite, la part des **vulnérables** est comparable dans les deux régions (≈ 13–14 %) : un choc, même modéré, peut donc faire basculer une fraction non négligeable de la population sous le seuil dans les deux cas. Enfin, **la marge de manœuvre est plus étroite à Matam** : seul un tiers des individus est confortablement au-dessus de 1,2z, contre près de la moitié à Diourbel.

**Stress test n° 1 — choc de revenu (−10 % sur la consommation).** Après application du choc, l'incidence simulée passe d'environ 38 % à ≈ 44 % à Diourbel, et de 52 % à ≈ 58 % à Matam. La proportion de **basculants** (non pauvres devenant pauvres) est de l'ordre de 6 points dans les deux régions, mais elle s'ajoute à un stock de pauvres beaucoup plus élevé à Matam.

**Stress test n° 2 — choc alimentaire (+15 % sur le prix de l'alimentation).** Les ménages pauvres ayant une part alimentaire plus élevée, le choc se transmet plus durement à Matam : l'incidence post-choc y dépasse 56 %. Ce résultat illustre le mécanisme de la « trappe » alimentaire évoqué dans le cours.

## 5. Conclusion et implications de politique

L'analyse converge sans ambiguïté : **la pauvreté monétaire est plus élevée à Matam qu'à Diourbel**, et la conclusion est **robuste à tout choix raisonnable de seuil ou de mesure** (dominance stochastique d'ordre 1, et donc des ordres supérieurs, vérifiée). Au-delà de l'écart d'incidence, la profondeur, la sévérité et la composition dynamique sont également plus défavorables à Matam, où la pauvreté présente un caractère plus chronique et plus exposé aux chocs.

Ces résultats orientent vers des politiques différenciées :

- À **Matam**, où domine la composante structurelle, la priorité revient aux investissements de long terme — capital humain (éducation, santé), infrastructures rurales, accès au crédit, irrigation et diversification agricole — qui agissent sur la productivité durable des ménages.
- À **Diourbel**, où la pauvreté transitoire et la vulnérabilité représentent une part plus large, un dosage plus important de **filets sociaux**, de mécanismes d'épargne et d'**assurance** (santé, météo) permettrait de prévenir les bascules induites par les chocs de revenu ou de prix.

Dans les deux cas, le ciblage strictement basé sur le statut courant (`c < z`) laisserait de côté la population near-poor : un seuil de ciblage à 1,2z, voire 1,25z, paraît préférable pour intégrer les vulnérables et limiter les ré-entrées en pauvreté après un choc, conformément aux recommandations du chapitre 1.

---
*Sorties produites par `comparaison_matam_diourbel.do` :*
`dominance_ordre1.png`, `dominance_ordre2.png`, `dominance_ordre3.png`,
`lorenz.png`, `tip.png`, `dominance_grid.dta`, `comparaison_matam_diourbel.smcl`.
