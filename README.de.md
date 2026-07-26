# Haemorasis Reliability Evaluation

Ein Evaluierungs-Framework für **Haemorasis**, eine KI-Pipeline zur
Hochdurchsatz-Analyse von Blutzellen in mikroskopischen Aufnahmen
(DKFZ / Cambridge Stem Cell Institute, *Nature Communications*, 2023).

Dieses Repository beantwortet eine sehr spezifische Frage:

> Kann Haemorasis einen wissenschaftlichen Mitarbeiter (WiMi) bei der
> Differenzierung von Blutzellen verlässlich ersetzen — nicht, indem es
> pro Einzelzelle genauer ist, sondern indem es **10.000+ Zellen pro
> Probe** analysiert statt der ~100 Zellen, die ein Mensch realistisch
> manuell zählen kann?

Die Frage ist relevant, weil ein Differentialblutbild eine
*Populationsstatistik* ist: Kliniker:innen nutzen den WBC-Anteil (oder die
Verteilung einzelner Subtypen), und die Präzision dieser Statistik
skaliert mit `1/√n`.

> **Englische Version:** siehe [README.md](README.md).

## Methodik im Überblick

1. **Synthetische Daten** — zwei Szenarien:
   * Szenario A: 100 nicht überlappende Zellen (wie eine WiMi-Stichprobe).
   * Szenario B: 10.000 dicht gepackte Zellen (wie Haemorasis sie liest).

   Der wahre WBC-Anteil ist auf 3 % festgelegt. Zu jedem Bild gehört eine
   JSON-Datei mit der vollständigen Ground Truth.

2. **Mock-Beobachter** — beide werden als *erwartungstreue* Bernoulli-
   Schätzer modelliert, damit die gemessene Präzisionslücke ausschließlich
   vom Stichprobenumfang herrührt.
   * `HaemorasisMock`: niedrige Rate an Miss- und Fehlklassifikationen,
     sieht aber jede Zelle.
   * `HumanReviewerMock`: hohe Per-Zell-Genauigkeit, aber auf 100 Zellen
     begrenzt.

3. **Benchmark** — misst Zählfehler und WBC-Fraktion-Fehler pro Szenario,
   schreibt `evaluations/benchmark_results.json`.

4. **Statistischer Vergleich** — Wilson-95-%-Konfidenzintervalle für beide
   Stichprobengrößen plus eine Monte-Carlo-Studie mit 2 000 Wiederholungen.
   Das Verhältnis der CI-Breiten (~10×) ist das zentrale Ergebnis; siehe
   die Grafiken unter [Ergebnisse](#ergebnisse).

5. **Reliability Report** — `docs/reliability_report.md` wird aus den
   Benchmark- und Statistik-Artefakten von `run_eval.py` zusammengesetzt.

## Ergebnisse

Das gesamte Argument in fünf Bildern (alle reproduzierbar — siehe unten).

**Womit jeder Beobachter arbeitet.** Beide Ausstriche haben dieselbe WBC-Fraktion
von 3 %. Der WiMi zählt ~100 gut getrennte Zellen von Hand; Haemorasis verarbeitet
10.000 dicht gepackte — die WBCs (violett/blau) sind die seltenen Ereignisse, die
geschätzt werden.

![Synthetische Ausstriche: 100 dünn besetzte vs. 10.000 dicht gepackte Zellen, beide bei 3 % WBC](docs/assets/sample_montage.png)

**Eine einzelne 100-Zellen-Zählung kann fast überall landen; eine
10.000-Zellen-Zählung nicht.** Das 95-%-Wilson-CI der WBC-Fraktion ist beim
WiMi rund **10× breiter**.

![95-%-Wilson-Konfidenzintervall: WiMi (n=100) vs. Haemorasis (n=10.000)](docs/assets/ci_comparison.png)

**Die Präzision skaliert mit 1/√n.** 100× mehr Zellen zu zählen bringt ~10×
engere Intervalle — die Betriebspunkte von WiMi und Haemorasis sind markiert.

![CI-Breite in Abhängigkeit von der Stichprobengröße](docs/assets/ci_width_vs_n.png)

**Was das für eine einzelne Probe bedeutet.** Über 5.000 Monte-Carlo-
Wiederholungen (beide Panels teilen sich die x-Achse). Eine 100-Zellen-
Zählung kann nur auf ganze Prozentwerte fallen und streut über den gesamten
klinisch relevanten Bereich; die 10.000-Zellen-Schätzung kollabiert auf den
wahren Wert.

![Monte-Carlo-Streuung der WBC-Fraktion-Schätzung](docs/assets/estimate_distribution.png)

**Und was das für die Übereinstimmung zweier Beobachter bedeutet.** Zählt man
denselben Patienten zweimal, weichen zwei WiMis in **36 % der Fälle** um mehr als
das Doppelte voneinander ab, während zwei Haemorasis-Läufe praktisch nie
voneinander abweichen. Punkte auf der Diagonalen stimmen überein; das rote
1-%-Gitter streut weit daneben.

![Reproduzierbarkeit: zwei unabhängige Zählungen desselben Patienten](docs/assets/reproducibility.png)

Grafiken nach einer Modelländerung neu erzeugen:

```bash
python scripts/make_readme_figures.py       # schreibt docs/assets/*.png
```

## Schnellstart

```bash
python -m venv .venv
source .venv/bin/activate          # bzw. .venv\Scripts\activate unter Windows
pip install -r requirements.txt

# Gesamte Pipeline (Daten, Benchmark, Statistik, Report).
# Für einen schnellen Durchlauf: --fast
python run_eval.py --fast

# Einzelne Schritte
python scripts/generate_synthetic_data.py --samples 2
python -m src.benchmark_haemorasis
python -m src.statistical_comparison
```

Tests:

```bash
pytest
```

## Repository-Struktur

```
.
├── run_eval.py                        # Ende-zu-Ende-Pipeline
├── scripts/
│   ├── generate_synthetic_data.py     # Bildgenerator (Szenario A + B)
│   └── make_readme_figures.py         # committete README-Grafiken -> docs/assets/
├── src/
│   ├── haemorasis_mock.py             # Mock-Beobachter
│   ├── benchmark_haemorasis.py        # Benchmark pro Stichprobe
│   └── statistical_comparison.py      # Wilson-CI + Monte Carlo
├── tests/                             # pytest-Unit-Tests
├── data/                              # generierte Bilder + Ground Truth
├── evaluations/                       # Benchmark- + Statistik-Output
├── docs/
│   ├── assets/                        # committete README-Grafiken (*.png)
│   ├── methodology.md
│   └── reliability_report.md          # wird aus Pipeline-Output erzeugt
├── requirements.txt
├── LICENSE
└── .gitignore
```

## Wissenschaftliche Begründung

Per-Zell-Genauigkeit ist hier eine Nebensache. Eine WiMi mit dem Mikroskop
ist pro Zelle bereits >99 % korrekt — mehr Sorgfalt bringt sie nicht weiter.
Der Hebel ist die Stichprobengröße: 100× mehr Zellen pro Probe. Genau das
quantifiziert dieses Framework. Das Hauptexperiment — Wilson-CI für den
WBC-Anteil bei n = 100 gegen n = 10.000 — ist trivial reproduzierbar, und
der Faktor 10 in der CI-Breite ist das eigentliche Argument.

## Grenzen

* Haemorasis selbst ist in diesem Repo **gemockt**; das reale Modell wird
  nicht mitgeliefert. Der Mock verwendet unabhängige Bernoulli-Fehler, was
  bewusst idealisiert ist — echte Segmentierungsfehler sind räumlich
  korreliert (verpasste Zellen häufen sich in dichten Regionen). Eine
  echte Evaluation würde die reale Pipeline instrumentieren und
  `HaemorasisMock` ersetzen.
* Die synthetischen Bilder sind cartoonartig; sie dienen primär als
  visueller Anker für die Ground-Truth-JSONs.
* Es wird nur der WBC-Anteil berichtet. Eine Erweiterung auf Zellsubtypen
  ist mechanisch und bleibt als Folgearbeit offen.

## Lizenz

MIT — siehe [LICENSE](LICENSE).
