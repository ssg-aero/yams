# Gradient méridien le long des stations obliques

Branche `fix/meridional-gradient`, empilée sur `fix/relaxation-stations`.

Ce correctif répare le chemin `SolverCase::use_meridional_grad` et l'active dans l'API
(`Options::meridional_gradient`, vrai par défaut). Avant lui, l'API faisait comme si
les stations étaient normales aux lignes de courant. Elle se trompait donc dans les
parties radiales dès que les stations étaient obliques (doc/design/radial-channel.md,
§ 1).

## 1. Équation d'équilibre le long d'une quasi-orthogonale

### 1.1 Notations

Les notations sont celles de Novak et Hearsey (1977) et du code
(`MeridionalGridPoint`).

- m : abscisse curviligne le long de la ligne de courant méridienne. Son vecteur
  unitaire est s = (cos φ, sin φ) dans (z, r), avec φ = atan2(dr/dm, dz/dm).
- l : abscisse curviligne le long de la station (quasi-orthogonale). Son vecteur
  unitaire est q = (sin γ, cos γ), avec γ = atan2(dz/dl, dr/dl).
- Projections :
  - q·s = sin(φ + γ) (`sgp`) ;
  - q·n = cos(φ + γ) (`cgp`), où n est la normale à la ligne de courant ;
  - dr/dl = cos γ.
- κ : courbure de la ligne de courant (`cur`).
- β = atan2(Wu, Vm), avec Wu = Vu − ωr.
- f : force par unité de masse. Elle est la somme de la force de l'aube (normale à W
  quand l'inclinaison ε est nulle) et de la force de pertes f_d.

### 1.2 Projection sur la station

On part de l'équation de quantité de mouvement projetée sur q, avec
(1/ρ)∇p = ∇h − T∇s et H = h + V²/2 (I = H − ωrVu dans le repère tournant) :

    q·[(V·∇)V] = −dh/dl + T ds/dl + f·q

Pour la partie méridienne :

    q·[(V·∇)V] = sin(φ+γ)·Vm dVm/dm + cos(φ+γ)·κ Vm² − (Vu²/r) cos γ

On en tire :

    d(Vm²/2)/dl = dH/dl − T ds/dl − (Vu/r) d(rVu)/dl + cos(φ+γ) κ Vm²
                  + sin(φ+γ) Vm dVm/dm − f·q                          (1)

d/dl désigne la dérivée totale le long de la station : elle contient déjà la part de
dH, ds et d(rVu) le long de m. Le terme en sin(φ + γ) est celui qui manquait. Il est
nul sur une station normale aux lignes de courant (φ + γ = 0).

### 1.3 Conduit (`eq_vu`, Vu imposé)

La seule force est celle des pertes. Elle est opposée à V et vaut |f_d| = T ds/dm·cos α
(T ds/dt = −f_d·V, avec d/dt = Vm d/dm). Sa composante méridienne est
f_dm = −cos²α·T ds/dm. On obtient :

    K = dH/dl − T ds/dl − (Vu/r) d(rVu)/dl
        + sin(φ+γ)·Vm² d ln Vm/dm          (K3)
        + cos²α·sin(φ+γ)·T ds/dm           (K4)

Le terme cos(φ+γ)·κ·Vm² est porté par `G`.

### 1.4 Rangée d'aubes (`eq_bet`, β imposé, ε = 0)

On pose Vu = Vm tan β + ωr, et la force de l'aube f_a est normale à W.

- Sa composante tangentielle est fixée par le moment cinétique :
  f_u = (Vm/r)·d(rVu)/dm − f_du, où f_du est la composante tangentielle de la force de
  pertes.
- Sa composante méridienne s'en déduit : f_am = −tan β·f_au.
- La force de pertes, opposée à W, vaut |f_d| = T ds/dm·cos β. Elle a pour
  composantes :
  - f_dm = −cos²β·T ds/dm ;
  - f_du = −sin β cos β·T ds/dm.
- La composante méridienne totale vaut donc
  f_m = −tan β·(Vm/r)·d(rVu)/dm − T ds/dm·(sin²β + cos²β).
- On développe d(rVu)/dm = r tan β·dVm/dm + Vm·d(r tan β)/dm + d(ωr²)/dm.

On reporte f_m dans (1). Le terme en d(Vu²/2)/dl contient lui aussi dVm/dl, ce qui fait
apparaître un facteur 1/cos²β devant d(Vm²/2)/dl. Après multiplication par cos²β :

    d(Vm²/2)/dl = D Vm² + E Vm + F1
                + sin(φ+γ)·Vm² d ln Vm/dm                                  (F4)
                + cos²β·sin(φ+γ)·tan β·(Vm/r)·(Vm d(r tan β)/dm + d(ωr²)/dm)  (F5)
                + cos²β·sin(φ+γ)·T ds/dm                                    (F2·F3)

Le terme propre, sin(φ + γ)·Vm dVm/dm, et la part de la force de l'aube en dVm/dm,
sin(φ + γ)·tan²β·Vm dVm/dm, se somment en sin(φ + γ)·Vm dVm/dm/cos²β. Une fois
multiplié par cos²β, ce terme garde son coefficient de conduit (cos² + sin² = 1).

Contrôle : dans un diffuseur aubé en spirale logarithmique (r tan β constant, ω = 0),
l'aube ne porte aucune force, et F5 = 0. Le test `meridional_gradient_terms` reprend
ces termes un à un. Les termes en ε (inclinaison) restent ceux du code d'origine : ils
ne sont pas re-dérivés ici.

## 2. Pourquoi l'ancien chemin était faux

Mesures faites avec la sonde du diffuseur radial (test
`radial_diffuser_oblique_stations`, incompressible, sans rotation). Avec l'ancien
chemin activé :

| Décalage | Stations | Ancien chemin | Sans les termes |
|---|---|---|---|
| 10 % (cos 0,894) | 31 | 12,8 % | 4,85 % |
| 10 % | 61 | pas de convergence, 143 % | 4,85 % |
| 20 % (cos 0,707) | 31 | pas de convergence, 99 % | 9,37 % |
| 20 % | 61 | pas de convergence, 579 % | 9,37 % |

Les erreurs sont celles sur ρ·Vm·r.

L'ancien chemin avait cinq défauts :

1. **Couplage instable.** d(Vm²/2)/dm était pris sur le Vm de l'itération précédente,
   avec 10 sous-itérations sans relaxation. Une erreur de nombre d'onde k_m le long des
   lignes de courant revient multipliée par environ sin(φ + γ)·k_m/k_l. C'est
   pourquoi l'ancien chemin diverge quand on raffine les stations : k_m croît.
2. **Gradients nuls aux stations extrêmes** (i = 0 et i = ni − 1). Or ce sont
   justement les stations obliques du diffuseur (entrée et sortie).
3. **Terme de force de l'aube absent** : F5 manquait dans `F`.
4. **Pertes comptées en cos⁴β.** Le terme en ds/dm de `F` valait
   cos²β·(cos²β·sin(φ + γ)·T ds/dm) : le cos²β du conduit était pris deux fois.
5. **d(r tan β)/dm calculé à travers le bord d'attaque.** β y saute de l'angle de
   l'écoulement incident à celui de l'aube. Ce saut, dérivé sur une station, rend
   instable le rotor à bords inclinés (`annulus_rotor_traces`, résidu bloqué à 0,3).

## 3. Correctif

### 3.1 `compute_meridional_gradients` (`curvaturesolver.h`)

Cette passe remplace le bloc des 10 sous-itérations. Elle est appelée une fois par
itération, avant `compute_vm_distribution`.

- **d ln Vm/dm (`dlnVm_dm`) vient de la continuité, pas du Vm précédent.** Le tube de
  courant entre les lignes j − ½ et j + ½ porte un débit constant :
  ρ·Vm·cos(φ+γ)·(2π − θ)·r·dl/dj. On en tire
  d ln Vm/dm = −d ln(ρ cos(φ+γ) (2π − θ) r dl/dj)/dm.
  - Ce gradient ne dépend que de la grille et de la densité.
  - Le terme devient sin(φ + γ)·(d ln Vm/dm)·Vm², avec le Vm que l'intégration le long
    de la station est en train de calculer. Il se comporte donc comme le terme de
    courbure, sans retard d'une itération.
  - Il est exact dès que les lignes de courant portent le débit.
- **ds/dm, d(rVu)/dm.**
- **d(r tan β)/dm et d(ωr²)/dm** : seulement sur les stations d'une rangée où β est
  imposé, après le bord d'attaque. Ils valent 0 ailleurs.
- **Différences du second ordre** le long des lignes de courant :
  - parabole de Lagrange sur trois points d'espacement inégal (`detail::derivative_3`) ;
  - décentrées aux stations extrêmes et aux bords des rangées ;
  - premier ordre s'il n'y a que deux stations.
- Une aire de tube non positive ou non finie lève `SolverDivergence`.

### 3.2 `eq_bet` / `eq_vu` (`eqcurvaturesolver.h`)

Les termes sont ceux du § 1 : F4, F5, F2·F3 corrigé, K3 et K4. Sans
`use_meridional_grad`, tous les gradients méridiens restent à 0 : le cœur appelé
directement (Python, `SolverCase`) ne change pas.

### 3.3 API

- `Options::meridional_gradient{true}`.
- Option désactivée, l'API donne les résultats d'avant, bit à bit : vérifié sur
  Rotor 37 et sur le rotor à bords inclinés (grilles et solutions, `%a`).

## 4. Résultats

### 4.1 Diffuseur radial à stations obliques

L'erreur porte sur ρ·Vm·r (ρ Vm r constant pour l'écoulement source exact),
compressible, sans rotation, 11 lignes de courant jusqu'à 41 stations et 21 lignes
à 81 stations.

| cos(φ + γ) | 11 stations | 21 | 41 | 81 | Sans les termes |
|---|---|---|---|---|---|
| 0,894 | 5,9e-4 | 4,1e-4 | 1,9e-4 | 1,1e-4 | 4,85 % |
| 0,707 | 1,5e-3 | 9,8e-4 | 5,7e-4 | 3,1e-4 | 9,37 % |
| 0,447 | 4,4e-3 | 2,8e-3 | 1,6e-3 | 2,4e-4 | 17,4 % |

L'erreur décroît comme l'espacement des stations (premier ordre). Elle vient des
stations extrêmes, où la différence est décentrée et où β et la grille ont leurs bords.
Le nombre de lignes de courant n'y change rien (11 ou 21).

Les itérations diminuent aussi à cos 0,707 : 88 au lieu de 156 à 41 stations, et 226
au lieu de 610 à 81.

Tests :
- `radial_diffuser_oblique_stations` : 21 stations, borne 6e-4 à cos 0,894 et 1,3e-3
  à 0,707. Il vérifie aussi, option désactivée, l'ancienne erreur et son
  avertissement.
- `radial_diffuser_oblique_refinement` : l'erreur passe sous 0,7 fois la précédente de
  21 à 41 puis de 41 à 81 stations.
- `radial_diffuser_very_oblique_stations` : cos 0,447, erreur sous 3e-3, avertissement.

### 4.2 Rotor 37 (31 stations, défauts)

| | Sans les termes | Avec |
|---|---|---|
| Itérations (Blended) | 110 | 109 |
| Itérations (double différentiation) | 84 | 97 |
| Rapport de pression totale (moyenne en débit) | 3,2384 | 3,2469 (+0,26 %) |
| Rapport de température totale | 1,3986 | 1,3995 (+0,07 %) |
| Vm en sortie, écart max. | | 0,84 % |
| Zigzag (Blended / double différentiation) | 0,19 / 0,61 | 0,18 / 0,41 |

Les stations du rotor 37 sont obliques jusqu'à sin(φ + γ) = 0,36, en particulier près
du bord d'attaque.
- **Localement**, Vm change jusqu'à 39 % au moyeu, sur la première station après le
  bord d'attaque. Sans les termes, Vm y tombait de 143 à 80 m/s, et cette chute
  n'était équilibrée par rien le long de la station. Avec les termes, la station est
  plus uniforme : 111, 110, 109, 105 et 113 m/s du moyeu au carter, contre 80 à
  117 m/s sans.
- **Ce n'est pas un effet de discrétisation.** Le rapport de pression converge avec
  le raffinement dans les deux cas :

  | Stations | Sans les termes | Avec |
  |---|---|---|
  | 31 | 3,2384 | 3,2469 |
  | 61 | 3,2366 | 3,2459 |
  | 121 | 3,2359 | 3,2457 |

  L'écart de +0,3 % est donc un vrai terme physique, que l'ancien calcul omettait.

Le test `rotor37` voit le zigzag de la double différentiation divisé par 2 au lieu de
3 : le gradient méridien amortit surtout ses ondes à elle.

### 4.3 Centrifuge (`centrifugal_problem`)

| | Sans les termes | Avec |
|---|---|---|
| Itérations | 140 | 142 |
| Rapport de pression totale | 4,4756 | 4,4758 |
| Rapport de température totale | 1,5346 | 1,5346 |
| Vm, écart max. (moyeu, coude) | | 16,7 % |
| Vm en sortie, écart max. | | 2,3 % |

Le statut `FlowReversal` (un point au plancher) est inchangé.

Canal seul (sans aubes, Vu = 20 m/s) :
- 208 itérations sans les termes, 214 avec.
- Dans le diffuseur radial (pied au moyeu au-delà de r = 0,055 m), ρ·Vm·r est égal
  au moyeu et au carter à 0,3 % près sur chaque station. À la sortie du coude
  (r = 0,048 m), l'écart est de 6 % avec les termes, contre 13 % sans.
- Vm, lui, n'y est plus égal du moyeu au carter : les pieds de chaque station sont à
  des rayons différents. Le test `centrifugal` compare désormais ρ·Vm·r, alors qu'il
  comparait Vm, ce qui n'était vrai qu'avec l'erreur.

### 4.4 Autres tests changés

- **`propeller_stations` : 17 stations au lieu de 15.** À 15 stations, la contraction
  du sillage n'est pas résolue. Sans les termes, la vitesse en tête en sortie vaut
  déjà 12,6 m/s, contre 18,9 m/s à 31 stations. Avec les termes, elle tombe au
  plancher, et le statut devient `FlowReversal`. Le cas converge à 17, 19, 21 et 25
  stations, avec autant d'itérations ou moins que sans les termes.
- **`curvature_waves` et `curvature_three_point` : Vm en sortie à 1,5 % près entre
  les méthodes**, au lieu de 1 %. Le zigzag de la double différentiation entre dans
  les aires des tubes de courant : 1,3 % au moyeu à 41 stations, 0,3 % à 81.

## 5. Seuils sur cos(φ + γ)

Avec les termes, l'erreur reste petite tant que le calcul converge. Ce qui limite
désormais les stations obliques, c'est la convergence.

| cos(φ + γ) | Erreur (61 st.) | Itérations (31 / 61 st.) |
|---|---|---|
| 0,894 | < 2e-4 | 52 (41 st.) |
| 0,447 | 1,7e-3 | 127 / 512 |
| 0,371 | — | pas de convergence en 2000, avec ou sans les termes |
| 0,316 | — | idem au-delà de 21 stations |

Les seuils deviennent :

- **Avertissement : `warn_crossing_cos` passe de 0,9 à 0,5.** Il prévient que les
  itérations ralentissent et que la convergence se perd vers 0,37. Option désactivée,
  l'avertissement reste à 0,9 (`warn_crossing_cos_without_gradient`), avec l'ancien
  message sur l'erreur de 5 %.
- **Refus : `min_crossing_cos` reste à 0,3.**
  - Entre 0,3 et 0,37, un cas peut ne pas converger, mais le statut le dit : ce n'est
    pas un résultat faux en silence.
  - Le relever à 0,4 refuserait des grilles qui convergent sur moins de stations.
    C'est à décider.

## 6. Point ouvert : l'hélice sur des stations très serrées

L'hélice de tbf (`propeller_problem_yams_sign`) se comporte ainsi avec les termes :

- 17 stations : 508 itérations ;
- 31 stations : 1267 itérations ;
- 41 stations : 2012 itérations ;
- 51 et 61 stations : divergence en 200 à 300 itérations, avec des points au plancher.

Option désactivée, elle converge à 61 stations en 5755 itérations.

- **Où ça commence.** Aux stations du bord d'attaque, espacées de 0,004 de l'envergure.
  Les dérivées d ln(aire)/dm du tube de courant y atteignent 10 à 30.
- **Le terme en cause est F4**, le gradient propre de l'écoulement, dans la rangée. Si
  on le coupe dans la rangée, le cas converge à 51 stations, mais pas à 61 en 8000
  itérations.
- **Mécanisme probable.** Une erreur de position δ change F4 d'environ
  sin(φ + γ)·δ/(Δl·dm), et la courbure d'environ cos²β·δ/dm². Leur rapport,
  sin(φ + γ)·dm/(Δl·cos²β), est d'ordre 1 sur cette pale à 80°. Or le facteur de
  Wilkinson réduit à cos²β (`fix/relaxation-stations`) ne tient pas compte de F4.
- **Ce qui ne suffit pas.** Ajouter ce rapport au facteur c de la relaxation ne
  stabilise le cas à 51 stations qu'en le multipliant par 8. À 61 stations, le cas
  diverge toujours.

Le test `propeller_stations` à 61 stations tourne donc sans les termes. La suite est à
décider : un stencil de dérivation plus large que l'espacement des stations dans les
rangées serrées, F4 implicite dans l'intégration le long de la station, ou les termes
désactivés par défaut tant que ce cas n'est pas réglé.
