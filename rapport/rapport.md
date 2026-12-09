# Poussière désertique dans le PM2.5 de N'Djamena (Tchad) : ce que disent les observations, et pourquoi un modèle régional ne suffit pas encore à la chiffrer

*Mahamat Ali Ousmane — version 1.0.0, décembre 2026. Étude indépendante sur données publiques, sans relecture par des pairs.
Chaque chiffre renvoie à un fichier de `synthese/` ou des dossiers de calcul ; les règles fixées avant chaque test sont écrites dans l'en-tête des scripts correspondants.*

---

## Résumé

Le PM2.5 de N'Djamena est très élevé : **90 µg/m³ en moyenne et 131 µg/m³ en saison sèche** à la station de l'ambassade des États-Unis (2020–2025) ; la moyenne vaut environ 18 fois la valeur guide annuelle de l'OMS (5 µg/m³). Deux origines se mélangent : la **poussière désertique** (Sahara, dépression de Bodélé) et une **pollution locale non désertique** (combustion, poussière soulevée en ville).

**Résultat principal, tiré des seules observations** (PM2.5 de l'ambassade + observations météorologiques de l'aéroport) : en saison sèche (novembre–mars, 649 jours), la poussière désertique représente **entre 39 % et 67 %** du PM2.5 mesuré. La borne basse ne compte comme désertique que l'excédent des jours où la station signale de la poussière ou une visibilité ≤ 5 km ; la borne haute compte comme désertique tout ce qui dépasse un plancher local tiré des jours clairs. La part varie fortement d'un mois à l'autre (borne basse : 7 % en novembre, 53 % en février).

**Modélisation.** Nous avons cherché à préciser ce partage avec WRF-Chem (27 et 9 km, émission de poussière AFWA, météo ERA5), évalué par neuf critères fixés avant les résultats. Le travail a mis au jour et corrigé plusieurs erreurs d'entrée et de méthode, et montré deux points utiles à tout utilisateur de cette configuration : (1) avec la carte d'argile mondiale fournie avec WRF, la dépendance de l'émission AFWA à l'argile fait émettre un erg (le Djourab) 3 à 5 fois plus que la dépression de Bodélé par unité de surface (6 à 9 fois plus au total), à l'inverse des observations ; nous avons retiré cette dépendance ; (2) comparer la poussière PM2.5 du modèle (coupure géométrique) à un BAM-1020 (coupure aérodynamique) surestime la part désertique d'environ un facteur 1,3 à 2,2.

Après corrections, **le modèle retrouve la moyenne observée, mais par compensation** : il manque presque toute la poussière des jours de brume (fond régional) et il exagère les épisodes, surtout la nuit. Un test qui ramène le vent du modèle vers ERA5 ne change rien : **la météo n'est pas la cause**. Les diagnostics avec CAMS et des rétrotrajectoires désignent une poussière qui arrive de l'est (bords du domaine sans poussière, sources de l'est du Tchad éteintes par notre carte des sources) et le comportement de la couche d'air proche du sol la nuit. **Nous ne donnons donc pas de partage tiré du modèle** : la fourchette observée est le résultat, et nous écrivons précisément ce qu'il faudrait corriger.

---

## 1. Contexte et objectif
N'Djamena connaît une forte pollution particulaire en saison sèche, qui a deux origines :
- la **poussière désertique**, venue du Sahara et surtout de la dépression de Bodélé, à environ 600 km au nord-est ;
- des sources **non désertiques** : combustion (bois et charbon, déchets, groupes électrogènes, trafic) et poussière locale soulevée par l'activité humaine (une grande partie des routes ne sont pas goudronnées).

**Objectif :** estimer la part de chacune dans le PM2.5 mesuré, d'abord par les observations, puis avec un modèle régional confronté à des observations indépendantes.

La seule évaluation publiée d'un modèle de chimie-transport sur la mesure de N'Djamena est celle de Yarber & Jenkins (2026). Avec WRF-Chem/GOCART à 20 km, ils trouvent en saison sèche un biais moyen journalier de **+86 µg/m³** (corrélation 0,63), qu'ils attribuent surtout à un excès de poussière ; ils recommandent un meilleur traitement de la poussière, une résolution plus fine, des inventaires régionaux et le rappel de la météo vers une analyse (nudging). Nous n'avons pas trouvé de partage désertique / non désertique publié pour N'Djamena. Pour comparaison, à Bamako, la poussière crustale fait 24 % du PM2.5 en janvier 2009 (Doumbia et al., 2023, filtres et analyse PMF, site de trafic).

## 2. Données

### 2.1 PM2.5 de l'ambassade des États-Unis
- **Appareil :** BAM-1020, programme AirNow. C'est **la seule mesure de PM2.5 au sol à N'Djamena.**
- **Série :** fusion d'OpenAQ (site 8553) et de l'archive publique AirNow, qui comble une partie des trous. Décalages horaires corrigés (heures AirNow en début d'heure, décalées pendant l'heure d'été américaine).
- **Contrôle qualité :** saturations, valeurs bloquées, pics isolés et valeurs déclarées invalides repérés. Pour 2021, la série est identique à la référence publiée par Yarber (Zenodo 10.5281/zenodo.16455539).
- **Couverture :** du 02/08/2020 au 25/03/2025, **85,5 % des heures valides** (34 797 sur 40 685), **1 435 jours** d'au moins 18 heures valides. Panne réelle du 12/04 au 09/08/2023.

### 2.2 Observations météorologiques au sol
- **NOAA ISD** (messages synoptiques et METAR) : vent, visibilité, temps présent, température et point de rosée. N'Djamena (375 à 742 observations par fenêtre de 14 jours), Faya-Largeau (de jour seulement) et d'autres stations du Tchad et du Niger (15 en tout) pour l'évaluation de la météo du modèle. METAR de l'Iowa Mesonet en complément pour N'Djamena.

### 2.3 Satellites
- **MODIS Deep Blue** (Terra ~9h30, Aqua ~12h30) : épaisseur optique des aérosols (AOD) à 550 nm, toute la colonne, tous aérosols, de jour et par ciel clair. Lue sur les images NASA GIBS en décodant la palette. Une erreur de décodage de la classe « < 0 » a été corrigée le 05/12/2026 (effet limité au sud du domaine).
- **SEVIRI Dust RGB** (Meteosat, EUMETView) : signature infrarouge **de la poussière dense**, de jour comme de nuit. Classement des couleurs étalonné sur 5 images. **Il ne voit pas un voile léger.**

### 2.4 CAMS (réanalyse EAC4, toutes les 3 h)
PM2.5, AOD totale et AOD de la poussière, au point de N'Djamena et sur le domaine. **C'est un modèle** (avec assimilation de l'AOD MODIS), utilisé comme point de comparaison, jamais comme vérité.

### 2.5 Ce que mesure chaque observation
| Source | Mesure | Ne permet pas, à elle seule, de dire |
|---|---|---|
| Ambassade | PM2.5 au sol, toutes origines | l'origine des particules |
| MODIS | propriétés optiques de la colonne, tous aérosols, de jour, ciel clair | l'émission, l'altitude, la nature |
| SEVIRI | présence de poussière **dense** | l'émission ; un voile léger |
| Visibilité, temps présent | transparence de l'air près du sol ; poussière signalée par l'observateur | la colonne ; un mélange de causes |

**Aucune ne mesure les émissions.** Elles disent **où et quand** il y a de l'aérosol, pas **pourquoi**.

## 3. Ce que disent les observations

### 3.1 Niveaux, saisons, cycle diurne (ambassade)
- **Moyenne :** 90 µg/m³ sur les heures valides ; médiane horaire 50.
- **Saisons :** **131 µg/m³ en saison sèche** (novembre–avril), **26 en saison des pluies** (juin–septembre) ; maximum en février–mars (155–157).
- **Normes :** 95 % des jours dépassent la valeur guide journalière de l'OMS (15 µg/m³), 66 % dépassent 45.
- **Cycle diurne** (médianes, heure locale) : deux pics, à 8 h (82) et à 20 h (109), creux l'après-midi (34–37 entre 13 h et 16 h) : signature d'émissions locales piégées dans une couche d'air basse le matin et le soir.

### 3.2 CAMS face à la mesure
- Sur 11 604 heures communes, **CAMS sous-estime de 41 %** (54 contre 92 µg/m³). Corrélation 0,54 à l'heure, 0,74 au jour : CAMS suit bien les **épisodes de poussière**.
- Les jours où la poussière fait moins de la moitié de l'AOD de CAMS (373 jours), la corrélation tombe à 0,36 : **la part non désertique est mal représentée** dans CAMS.

### 3.3 Le gradient Bodélé → N'Djamena (10 fenêtres de 14 jours, 2020–2025)
Pour chaque saison sèche, une fenêtre « propre » et une fenêtre « tempête » ont été choisies d'après la fréquence de poussière signalée à l'aéroport.
- **MODIS :** l'AOD baisse de ÷6 à ÷14 entre Bodélé et N'Djamena en fenêtre propre, de ÷2,7 à ÷3,5 en fenêtre tempête (sauf 2022-23 et 2023-24) (`gradient_observe.csv`, `fig_gradient_observe.png`). En saison propre, elle tombe à un fond d'environ 0,2 en 150 à 200 km. Le panache s'étire vers l'ouest-sud-ouest ; **N'Djamena est en bordure de son axe.**
- **SEVIRI** (fenêtre 5, toutes les heures) : poussière dense 7 % du temps à Bodélé, 1 % au-dessus de N'Djamena.
- **Visibilité ≤ 5 km à N'Djamena :** 1 à 14 % des observations en fenêtre propre, 46 à 58 % en tempête (sauf une : 16 %).

**Lecture :** Bodélé est une source concentrée ; la poussière dense atteint rarement N'Djamena en fenêtre propre, mais y arrive vraiment pendant les tempêtes.

## 4. Part désertique estimée par les observations seules (résultat principal)

### 4.1 Méthode (règles fixées avant le calcul)
Données : PM2.5 de l'ambassade + METAR/ISD de l'aéroport, novembre–mars 2020-21 à 2024-25, **649 jours valides**.
- **Jour de poussière :** code de temps présent de poussière (la station code 06, « poussière en suspension ») ou visibilité ≤ 5 km.
- **Jour clair :** aucun code de poussière ni de brume et visibilité ≥ 10 km toute la journée (29 jours seulement, la visibilité étant souvent plafonnée à 8–10 km ; variante à ≥ 8 km : 73 jours, résultats presque identiques).
- **Borne basse :** le niveau local est la médiane des jours clairs proches (± 15 jours, sinon médiane du mois) ; seule la partie au-dessus de ce niveau, **les jours de poussière seulement**, est comptée comme désertique. Toute poussière des autres jours est comptée comme locale → borne basse.
- **Borne haute :** la variation diurne des jours clairs au-dessus du niveau bas du jour (10e centile horaire) est au moins locale ; on en tire un plancher local mensuel (38 à 59 µg/m³ selon le mois et la variante) ; **tout le reste** du PM2.5 de chaque jour est compté comme désertique → borne haute.
- **Contrôle de l'hypothèse « le niveau local ne change pas les jours de poussière » :** le pic du soir (19–21 h moins 14–16 h), signature de la combustion locale, vaut 94 µg/m³ les jours clairs et 93 les jours de poussière.

### 4.2 Résultats (`part_desertique_observee.txt`, `borne_haute_observee.txt`, `fig_fourchette_finale.png`)
- **Saison sèche : 39 % à 67 %** (borne haute selon 4 variantes : 62 à 67 %).
- Borne basse **par mois** : novembre 7 %, décembre 29 %, janvier 46 %, février 53 %, mars 42 % ; **par saison** : de 27 % (2024-25) à 47 % (2021-22).
- **Par fenêtre** (utilisée ensuite pour juger le modèle) :

| Fenêtre | Période | Part désertique observée |
|---|---|---|
| F1 propre 2020-21 | 06–19/01/2021 | 30 – 55 % |
| F2 poussière 2020-21 | 18–31/03/2021 | 55 – 80 % |
| F3 propre 2021-22 | 19/12/2021 – 01/01/2022 | 25 – 54 % |
| F5 propre 2022-23 | 09–22/12/2022 | 19 – 57 % |

**Ce que la fourchette ne dit pas :** elle repose sur une seule station, sur des observations de visibilité souvent plafonnées, et sur l'hypothèse d'un niveau local stable d'un jour à l'autre. La « poussière » comptée ici est tout ce qui accompagne un jour de poussière signalé : elle peut inclure de la poussière locale soulevée par le même vent. C'est une fourchette large mais tirée sans modèle.

## 5. Modélisation

### 5.1 Configuration finale (v3)
| Élément | Choix |
|---|---|
| Modèle | WRF-Chem 4.7.1, avec une ligne modifiée (voir 5.2, point 4) |
| Météo | ERA5 (Copernicus), conditions initiales et aux bords ; sans rappel (le rappel a été testé, voir 6.4) |
| Domaines | 27 km (3,6–24,9 N ; 3,8–28,2 E) et 9 km (9,9–17,8 N ; 11,9–20,1 E) |
| Couche limite / surface | MYNN / Noah |
| Poussière | AFWA (`dust_opt=3`) **sans dépendance à l'argile** (efficacité β quasi constante, voir 5.2) ; masque de végétation (`dust_veg=1`) |
| Carte des sources | érodabilité de Ginoux (EROD) × poids tirés de SEVIRI (voir 5.3) |
| Chimie | `chem_opt=300` (GOCART simple), poussière seule (pas d'émissions humaines), traceur passif |
| Dépôt | dépôt sec et sédimentation ; pas de lessivage (saison sèche) |
| Effet radiatif des aérosols | non (`aer_ra_feedback=0`) |
| Conditions chimiques aux bords | **nulles** (aucune poussière n'entre) |
| Intensité de l'émission | `dust_alpha` recalé sur l'AOD MODIS régionale (voir 5.4) |
| PM2.5 de poussière du modèle | **coupure aérodynamique** : 0,72 × classe 1 (bornes 0,57 et 0,97) (voir 5.2, point 6) |

### 5.2 Erreurs trouvées et corrigées en cours de route
La mise au point a été faite sur plusieurs fenêtres. Les erreurs et défauts suivants ont été trouvés, compris et corrigés (les points 4 et 5 sont des choix de modélisation) ; les calculs faits avant chaque correction ont été abandonnés ou recalculés.
1. **Aucun dépôt sec de la poussière** avec `chem_opt=401` : le code l'interdit (`numgas = 0`). → `chem_opt=300`.
2. **Argile et sable à zéro** dans les fichiers d'entrée (01/12/2026). → entrées refaites ; depuis, **les valeurs** de chaque entrée et le fonctionnement de **chaque processus** sont vérifiés dès les 6 premières heures de chaque calcul.
3. **Humidité du sol initiale négative** dans certaines couches (minimum −0,006) : Noah les rend humides en trois jours et 1 à 12 % du désert n'émet plus. → couches ≤ 0 remplacées par la plus petite valeur positive de la même maille (`corriger_smois.py`).
4. **L'argile pilotait la carte des sources (choix de modélisation, pas une erreur de code).** Dans AFWA, l'efficacité du bombardement β suit la relation de Marticorena & Bergametti (1995) : β = 10^(13,6 × argile − 6), l'argile étant une fraction massique plafonnée à 0,20 (même forme dans d'autres modèles, par exemple CTSM : 13,4). Avec la carte d'argile fournie avec WRF (FAO, 0–30 cm, en grands blocs, peu fiable au Sahara), β était 15 à 40 fois plus grand sur l'erg du Djourab (21 % d'argile) que sur Bodélé (8 %), et le Djourab émettait 3 à 5 fois plus par unité de surface (6 à 9 fois plus au total), à l'inverse de MODIS et de SEVIRI ; 73 à 79 % de l'émission du domaine venait de mailles au plafond. Une deuxième carte mondiale (SoilGrids 2.0) donne des valeurs très différentes (Bodélé 20 %, Djourab 18 %) : l'entrée est incertaine d'un facteur 2 à 3, ce qui change β d'un facteur 10 ou plus. **Nous avons donc retiré la dépendance à l'argile**, en utilisant la forme écrite dans l'article de description du schéma (LeGrand et al., 2019, GMD 12, 131 : β = 10^(0,134 × argile − 6), argile en fraction), qui rend β presque constant (1,00 à 1,06·10⁻⁶). *Remarque :* le texte de cet article et le code diffèrent d'un facteur 100 sur le coefficient ; le code suit la forme habituelle (même coefficient que CTSM, soit 0,134 × argile en pourcentage), et l'article note lui-même que sa forme « sous-représente peut-être » l'effet du sol. Notre choix revient donc à **supprimer volontairement l'effet de l'argile**, pas à corriger le code. → une ligne modifiée (`module_gocart_dust_afwa.F`, l. 595) dans une copie séparée de WRF-Chem.
5. **Carte des sources.** Même sans l'argile, l'érodabilité EROD (Ginoux, topographique) ne distingue pas Bodélé d'une bande de sols située sur le trajet vers N'Djamena (0,84 contre 0,76), alors que SEVIRI y voit 7 à 40 fois moins de poussière dense en saison propre. → poids SEVIRI (5.3).
6. **Définition du PM2.5 de poussière.** Le modèle coupe à 2,5 µm **géométrique** ; le BAM-1020 coupe à 2,5 µm **aérodynamique**, soit environ 1,6–1,9 µm géométrique pour une poussière de masse volumique 2,5 g/cm³. → seule la classe de taille 1 compte, et seulement en partie (0,57 à 0,97 selon la distribution des tailles dans la classe ; valeur centrale 0,72 avec la distribution de Kok, 2011). L'ancienne définition surestimait le PM2.5 de poussière d'un facteur 1,3 à 2,2 ; **l'« excès au sol » que nous croyions voir en saison propre était en grande partie cet artefact.**

### 5.3 Carte des sources tirée de SEVIRI
- Fréquence de poussière dense SEVIRI, **images de 9 h UTC seulement**, sur 437 jours de saison sèche **en dehors** de toutes les fenêtres simulées ; relief > 800 m exclu ; lissage de 0,25°. Poids = fréquence / médiane de Bodélé, borné entre 0,05 et 1 ; EROD × poids.
- **Histoire de la règle, écrite telle quelle :** une première règle, fixée d'avance (toutes heures, normalisée par le 95e centile), a échoué à son propre contrôle (la bande pesait autant que Bodélé, car SEVIRI voit aussi la poussière transportée). La règle « 9 h » a été choisie **après** avoir vu les fréquences par heure, mais avant toute simulation et sans regarder N'Djamena ; elle s'appuie sur le fait que l'émission de Bodélé suit la rupture matinale du jet de basse couche nocturne (Washington & Todd, 2005) : sur l'Afrique du Nord, 65 % des activations de sources vues par SEVIRI ont lieu entre 6 et 9 h UTC (Schepanski et al., 2009). Elle a passé deux tests fixés d'avance : stabilité entre deux groupes d'années (poids à moins d'un facteur 2) et absence de faux signal par vent faible à Faya.
- Poids médians : Bodélé 1,00 ; bande du trajet 0,35 ; Kanem 0,13 ; Djourab 0,05.
- **Conséquence :** SEVIRI n'est plus une donnée tout à fait indépendante pour juger la répartition des sources du modèle.

### 5.4 Recalage de l'intensité
La poussière étant un traceur passif sans rétroaction, les concentrations sont proportionnelles à `dust_alpha`. Règle fixée d'avance : facteur c = AOD MODIS / AOD poussière du modèle sur la région 13–20 N, 10–24 E, **N'Djamena exclue** (± 1,5°), aux mêmes passages, sur F2. Résultat : **c = 0,651** (38 379 pixels), `dust_alpha` = 239,8. Contrôle avec CAMS sur la même région : **c = 0,373**. MODIS et CAMS diffèrent d'un facteur 1,75 : **le niveau absolu de la poussière du modèle est incertain d'au moins ce facteur.**

### 5.5 Évaluation : neuf critères fixés avant les résultats
1. processus actifs (dépôt, émission) ;
2. contraste d'AOD Bodélé / Kanem à moins d'un facteur 2 de MODIS ;
3. baisse d'AOD Bodélé → N'Djamena au moins égale à la moitié de celle de MODIS ;
4. colonne au-dessus de N'Djamena entre 0,5 et 2 fois MODIS ;
5. PM2.5 de poussière ≤ PM2.5 mesuré total ;
6. corrélation journalière ≥ 0,6 et pas d'excès l'après-midi ;
7. biais de vent à 10 m < 1 m/s ;
8. **pas de compensation** (ajouté le 08/12) : critères 5 et 4 vérifiés séparément sur les jours de fond et les jours d'épisode ;
9. **la part désertique du modèle recoupe la fourchette observée** (section 4) (adopté le 08/12).

**Aucun partage n'est donné si un critère échoue.** Pour chaque test de diagnostic, la prédiction et la règle de décision ont été écrites avant le calcul (en-tête des scripts, par exemple `bilan_nudging.py`).

*Remarque : dans la chaîne de calcul, les critères 5 et 8 utilisent encore l'ancienne définition géométrique ; les chiffres corrigés sont donnés ci-dessous.*

## 6. Résultats du modèle

### 6.1 Avant le retrait de l'argile et la nouvelle carte (configuration v2, fenêtres F1, F2, F3, F5)
| Fenêtre | Observé | Modèle (coupure aérodynamique bas–central–haut) | Critère 9 |
|---|---|---|---|
| F1 propre 2020-21 | 30–55 % | 37 / 46 / 62 % | recoupe |
| F2 poussière 2020-21 | 55–80 % | 38 / 48 / 65 % | recoupe par un bord |
| F3 propre 2021-22 | 25–54 % | 75 / 94 / 127 % | **au-dessus** |
| F5 propre 2022-23 | 19–57 % | 35 / 44 / 59 % | recoupe |

Même quand la moyenne recoupe, les sources sont mal placées (Djourab émettant 6 à 9 fois plus que Bodélé au total ; colonne au-dessus de N'Djamena ×2 à ×3 par rapport à MODIS et CAMS en saison propre) et le critère 8 échoue sur les quatre fenêtres. Ces résultats ont conduit à arrêter la relance des 10 fenêtres le 07/12 et à chercher la cause (5.2, points 3 à 6).

### 6.2 Configuration corrigée v3, fenêtre F2 (18–31/03/2021) (`fig_f2_v3_complet.png`)
Sans dépendance à l'argile, avec la carte SEVIRI, l'humidité du sol corrigée et le recalage :
- **Moyenne :** 146 µg/m³ de poussière PM2.5 contre 244 µg/m³ mesurés au total, soit **60 %** (bas–haut : 47–81 %) : **dans la fourchette observée (55–80 %)**. Critère 9 réussi.
- **Mais par compensation :**
  - **jours de brume (18–23/03)** : 3 à 18 µg/m³ dans le modèle, contre 0–139 µg/m³ de poussière observée (moyenne des bornes 22–85) ;
  - **épisodes (24–30/03)** : jusqu'à 378 µg/m³ par jour (26/03, observé 166–200), avec des **pics de nuit de 820 à 1 340 µg/m³** de poussière seule, souvent au-dessus du PM2.5 total mesuré à la même heure (jusqu'à 1,9 fois le 26/03) ;
  - **début de l'épisode du 24/03 : 17 h de retard** ;
  - 6 jours sur 12 dans la fourchette observée ; corrélation journalière 0,64 (0,82 avant correction).
- Critère 8 : **échec** (fond trop bas).

**Le retrait de l'argile et la nouvelle carte ont amélioré la répartition des sources (par unité de surface, Bodélé émet maintenant plus que le Djourab et deux fois plus que la bande du trajet, comme le demandent MODIS et SEVIRI), mais pas la série à N'Djamena.** Un recalage, qui multiplie tout par un même facteur, ne peut pas corriger cette forme.

### 6.3 La météo du modèle (sans nouveau calcul) (`fig_eval_meteo_era5.png`, `fig_eval_meteo_stations.png`)
- **Face à ERA5, même grille :** le jet de basse couche au-dessus de Bodélé est trop faible (925 hPa : −2,0 m/s en F2, −3,9 m/s en F3) ; l'écart vectoriel du vent à 925 hPa sur la zone source et le trajet passe d'environ 3 m/s au départ à **5–7 m/s dès le 2e jour** (dérive de la circulation).
- **Face à 15 stations (9 à 13 par fenêtre) :** biais de vent à 10 m médian de −0,2 à +0,9 m/s ; le modèle n'a presque pas de vents calmes (0–2 % des heures contre 2–11 %) ; nuits trop froides de 2 à 4 °C, air trop sec. À Faya, le vent du modèle est plus fort que celui de la station, **mais ERA5 aussi** : l'écart vient en partie de la station (oasis, point contre maille de 27 km).

### 6.4 Test : le vent rappelé vers ERA5 (règle écrite avant le calcul) (`bilan_nudging.md`, `fig_bilan_nudging.png`)
Seule différence avec la v3 : rappel du vent (u, v) vers ERA5 au-dessus de la couche limite, sur les deux domaines. Règle : réussite si la compensation disparaît, si le début du 24/03 est à 6 h près et si la corrélation journalière atteint 0,7.

| Mesure | Sans rappel | Avec rappel |
|---|---|---|
| Écart vectoriel à ERA5, 925 hPa (m/s) | 5,5 | 3,0 |
| Jours dans la fourchette observée | 6 / 12 | 5 / 12 |
| Corrélation journalière avec le milieu de la fourchette | 0,70 | 0,69 |
| Jours de fond (observé 22–85 µg/m³) | 13 | 19 |
| Jours d'épisode (observé 217–263 µg/m³) | 227 | 191 |
| Retard du début du 24/03 | 17 h | 19 h |

**Verdict : échec.** Le rappel fonctionne (l'écart au vent d'ERA5 est presque divisé par deux), mais les séries horaires restent presque superposées. **La dérive de la circulation n'explique pas les écarts.**

*Note de méthode : un essai à blanc sur les sorties partielles a révélé, avant le résultat, que les moyennes journalières du modèle étaient prises sur 24 h alors que la fourchette observée ne compte que les heures mesurées. Les deux simulations sont maintenant moyennées sur les heures mesurées ; cela rend la version sans rappel moins favorable (jours de fond : 37 → 13 µg/m³).*

### 6.5 D'où viendrait la poussière manquante (sans nouveau calcul) (`diag_brume_bords.txt`, `fig_diag_brume_bords.png`)
- **CAMS voit le fond que le modèle n'a pas.** Jours de brume : AOD poussière à N'Djamena 0,32 dans CAMS contre 0,09 dans le modèle. Jours d'épisode : 0,72 contre 2,13 (modèle ×3).
- **Rétrotrajectoires avec le vent ERA5 (925 hPa)** : l'air des jours de brume vient de l'**est et du nord-est** (Soudan, sud de la Libye, est du Tchad) ; 40 trajectoires sur 48 sortent du domaine en environ 3 jours, surtout par le bord est, où CAMS a une AOD poussière de 0,19.
- **Cartes :** le modèle concentre sa poussière dans le panache Bodélé → lac Tchad, qui passe à l'ouest de N'Djamena, et laisse l'est du Tchad propre ; CAMS y a 0,2 à 0,3 partout.
- **Épisode du 24/03 :** CAMS fait monter la poussière à quelques heures près (6–9 h UTC ; BAM : 3–6 h UTC) ; le modèle a 19 h de retard même avec le vent d'ERA5. L'air vient encore de l'est, avec peu de poussière au bord (0,1–0,3) : **la poussière du début d'épisode serait soulevée en chemin**, dans l'est du Tchad, où notre carte n'a pas de source active. *Hypothèse cohérente, non démontrée.*
- **Ordre de grandeur :** environ la moitié du fond manquant pourrait entrer par le bord est ; le reste viendrait de sources sur le chemin. Sur l'ensemble de F2, la poussière qui devrait entrer par les bords vaut environ 11 % de l'émission du modèle (5 % en saison propre).

## 7. Ce que l'on peut conclure
1. **La part désertique du PM2.5 de N'Djamena en saison sèche est comprise entre 39 et 67 %**, d'après les seules observations, avec une forte variation mensuelle. C'est notre résultat.
2. **Le modèle ne permet pas de préciser ce partage.** Il retrouve la moyenne de la fenêtre corrigée (60 %), mais en compensant un fond absent par des épisodes trop forts. Donner son chiffre serait donner un résultat juste pour de mauvaises raisons.
3. **Causes identifiées et écartées :**
   - identifiées et corrigées : répartition des sources pilotée par une carte d'argile peu fiable (dépendance retirée), carte d'érodabilité qui ne distingue pas les vraies sources (poids SEVIRI), humidité du sol négative, définition du PM2.5 ;
   - écartées par un test : dérive de la circulation (rappel vers ERA5 sans effet), emplacement du panache pour les jours de brume (rien dans un rayon de 150 km), dépôt et sédimentation (conformes à la physique), optique (efficacité d'extinction 0,61–0,74 m²/g) ;
   - restantes, chiffrées sans être corrigées : **poussière absente aux bords**, **sources de l'est du Tchad éteintes par la carte**, **pics de nuit** (couche d'air proche du sol), **niveau absolu incertain d'un facteur 1,75** (MODIS contre CAMS).

## 8. Limites
- **Une seule station de PM2.5 au sol**, et une seule fenêtre calculée avec la configuration finale (F2) : les fenêtres F1, F3 et F5 n'ont pas été refaites en v3.
- **Fenêtres choisies aux extrêmes** de la fréquence de poussière : un retour vers la moyenne fait paraître un modèle trop haut en fenêtre « propre » et trop bas en fenêtre « tempête ». Les résultats par fenêtre ne se généralisent pas à toute la saison.
- **Fourchette observée large** (39–67 %), tirée de visibilités souvent plafonnées et d'une hypothèse de niveau local stable.
- **MODIS peu fiable au-dessus de N'Djamena en saison propre** (AOD 0,09–0,19, proche de l'incertitude de Deep Blue ; corrélation avec le BAM aux passages −0,10 à +0,07), et douteux au-dessus de surfaces claires comme Bodélé.
- **Carte des sources tirée de SEVIRI :** SEVIRI n'est plus indépendant pour juger la répartition ; poids de la bande connu à un facteur 2 près ; règle « 9 h » choisie après avoir vu les fréquences par heure (écrit en 5.3).
- **Pas de conditions chimiques aux bords**, pas d'effet radiatif de la poussière, pas d'émissions humaines dans le modèle.
- **Niveau absolu** recalé sur MODIS, incertain d'un facteur 1,75 (CAMS).
- **Poussière locale soulevée par l'activité humaine** : représentée dans aucun modèle.
- Les critères 5 et 8 de la chaîne de calcul utilisent encore la définition géométrique du PM2.5 (chiffres corrigés donnés à part).

## 9. Ce qu'il faudrait faire ensuite (non fait)
1. **Conditions aux bords tirées de CAMS** (poussière en 3D, conversion de ses 3 classes de taille vers les 5 de GOCART).
2. **Carte des sources élargie à l'est du Tchad** (Ouaddaï, Batha, Ennedi), par exemple à partir de fréquences SEVIRI de plusieurs heures ou d'une carte de sources publiée.
3. **Couche limite nocturne :** comparer à des profils (radiosondages, CALIPSO) et tester un autre schéma de couche limite sur les pics de nuit.
4. **Une deuxième mesure de PM2.5** à N'Djamena (capteurs à bas coût étalonnés sur le BAM), et des filtres analysés chimiquement pour séparer crustal et combustion, comme à Bamako.
5. Signaler aux auteurs du schéma AFWA l'écart d'un facteur 100 entre le texte de LeGrand et al. (2019) et le code pour β, et tester une carte d'argile régionale plutôt que de retirer l'effet de l'argile.

## 10. Données, code et reproductibilité
- Scripts : `scripts/` (chaîne `enchainer_v3.py`, critères, diagnostics, figures) ; Python 3.12 (numpy, pandas, netCDF4, matplotlib, scipy).
- WRF-Chem 4.7.1 et la ligne modifiée : `LISEZMOI_BETA.txt`.
- Les sorties du modèle (plusieurs dizaines de Go) ne sont pas déposées ; les séries et tableaux qui servent au texte le sont (`synthese/`).
- Données publiques : AirNow / OpenAQ (ambassade), NOAA ISD, Iowa Mesonet, NASA GIBS (MODIS), EUMETView (SEVIRI), Copernicus (ERA5, CAMS EAC4), SoilGrids (ISRIC).

---
**Références :** Yarber & Jenkins 2026 (JGR Atmospheres, doi:10.1029/2025JD045007) ; LeGrand et al. 2019 (GMD 12, 131) ; Marticorena & Bergametti 1995 (JGR 100, 16415) ; code CTSM `DustEmisZender2003.F90` (github.com/ESCOMP/CTSM) ; Doumbia et al. 2023 (Atmosphere 14, 684) ; Ginoux et al. 2001 (JGR 106, 20255) ; Kok 2011 (PNAS 108, 1016) ; Washington & Todd 2005 (GRL 32, L17701) ; Schepanski et al. 2009 (JGR 114, D10201).
**Figures :** `fig_fourchette_finale.png`, `fig_part_desertique_observee.png` (panneau a), `fig_gradient_observe.png`, `fig_pm25_aerodynamique.png`, `fig_diag_argile.png`, `fig_carte_seviri_B.png`, `fig_f2_v3_complet.png`, `fig_eval_meteo_era5.png`, `fig_eval_meteo_stations.png`, `fig_bilan_nudging.png`, `fig_diag_brume_bords.png` ; compléments : `fig_seviri_frequence.png`, `fig_diag_erod.png`, `fig_bords_cams.png` (dossier `figures/`).
