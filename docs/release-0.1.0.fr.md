# Candidate pour la version 0.1.0

**Version proposée au mainteneur : `v0.1.0`.** Cette première version propose aux applications hôtes une API ESM distribuée depuis ce dépôt interne. Le paquet et son fichier de verrouillage portent déjà cette version. Le commit de la candidate et les empreintes des fichiers identifient les octets à distribuer.

## Résultats

Sur les **1 519 problèmes mathématiques** du corpus figé à `128388b`, le noyau obtient **1 270 réussites certifiées**. Les familles B, C, E et I passent intégralement. Compute Engine, mesuré avec le même protocole, obtient 101 réussites certifiées. Les mesures d’interface ont leur propre tableau. [Tableau par famille et par moteur](../benchmarks/SCOREBOARD.md)

| Résultat du noyau | Cas |
| --- | ---: |
| Réussite du benchmark avec certificat couvrant les points évalués | 1 270 |
| Certificat sur le domaine déclaré, sans verdict du benchmark | 236 |
| Verdict incorrect du benchmark, F349 | 1 |
| Énoncé sous-déterminé, F608 | 1 |
| Systèmes de Gröbner encore sans certificat | 11 |

Les 236 cas sans verdict se répartissent entre F (168), H (66), D (1) et J (1). Les causes comprennent les références exclues, les points utilisables trop rares et la limite de degré du correcteur J. F349 conserve son verdict incorrect sur la convention de branche observée, avec un certificat de portée plus étroite. Dans F608, deux primitives secondes de la même fonction diffèrent de C₁x+C₂. En famille G, 26 bases sur 37 passent, dont G21 et G29 sur ℚ et G22 dans son corps premier. Les 11 systèmes ouverts gardent le plafond de 2 048 bits. [Diagnostics et mesures](../benchmarks/README.md)

## Portée d’un certificat

Le vérificateur contrôle la relation de la requête sur son domaine et sous ses prémisses. L’empreinte lie l’évaluation aux expressions exactes, aux prémisses et à la relation. Une primitive certifiée vérifie F′=f là où les conditions consignées sont satisfaites. Une affirmation de complétude ou d’unicité exige sa propre justification. La confiance dépend du vérificateur et de ses règles arithmétiques. Les étapes portent le verdict `proven`, `refuted` ou `unchecked`. Un accord entre moteurs ou des essais numériques seuls laissent l’affirmation `unchecked`. Le verdict du benchmark est enregistré séparément.

## Appel hors ligne

L’API navigateur expose `compute`, `differentiate` et `integrate`. Le banc interne couvre davantage d’opérations, dont les bases de Gröbner. L’appel retourne `{result, trace}` ou une erreur structurée. Les étapes portent les prémisses utilisées et les obligations ouvertes.

```js
import { evaluate } from "./dist/index.js";

const reply = await evaluate({
  context: { domains: { x: "R" }, premises: [["NotEqual", "x", 0]], settings: {} },
  operation: "integrate", variable: "x", input: ["Divide", 1, "x"],
  relation: "derivative_equals_input"
}, { timeMs: 5000, memoryBytes: 32 * 1024 * 1024 });
if (reply.error) console.error(reply.error.code);
else console.log(reply.result, reply.trace.summary.status);
```

Le Worker ESM accepte `{id, request, budget}`. Les quatre fichiers de `dist/`, dont les notices de licence, sont livrés ensemble. [API, budgets et contrat Worker](cascad-integration.md)

## Reproduire la distribution

Deux constructions propres sur Linux x86-64, avec Node 24.7.0, npm 11.5.1 et le fichier de verrouillage du dépôt, ont produit des octets identiques. Depuis la racine d’un checkout du commit candidat, la procédure suivante repart des sources suivies. La commande `npm ci` utilise le registre ou le cache local. Le noyau construit fonctionne hors ligne.

```sh
set -eu
candidate=$(git rev-parse HEAD)
builddir=$(mktemp -d "$HOME/checked-cas-build.XXXXXXXX")
git archive "$candidate" -- browser cas prototypes package.json package-lock.json |
  tar -xf - -C "$builddir"
git show "$candidate:docs/dist-SHA256SUMS" > "$builddir/expected"
(cd "$builddir" && npm ci --no-audit --no-fund && npm run build &&
  LC_ALL=C sh -c 'sha256sum dist/*' > actual && diff -u expected actual)
```

La comparaison vérifie le contenu et la liste complète des fichiers produits. [Empreintes SHA-256](dist-SHA256SUMS)
