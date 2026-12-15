# Typowanie MLST genomów *Staphylococcus aureus* w Snakemake i Nextflow

Zautomatyzowany potok obliczeniowy, który dla złożeń genomów
*S. aureus* określa typ sekwencji (ST) metodą MLST, a następnie buduje
i wizualizuje drzewo filogenetyczne znalezionych ST. Potok został napisany w dwóch wersjach. Pliki potrzebne do uruchomienia wersji Nextflow znajdują się w folderze nextflow/.

## Czym jest MLST?

MLST (*multi locus sequence typing*) jest to metoda oceny pokrewieństwa
szczepów bakterii. Jest ona stosowana na przykład w epidemiologii szpitalnej. Opiera
się na sekwencjach fragmentów 7 genów (przedstawionych w tabelce poniżej) metabolizmu podstawowego:

| Gen    | Produkt                              |
|--------|--------------------------------------|
| *arcC* | kinaza karbaminianowa                |
| *aroE* | dehydrogenaza szikimianowa           |
| *glpF* | kinaza glicerolowa                   |
| *gmk*  | kinaza guanylanowa                   |
| *pta*  | acetylotransferaza fosforanowa       |
| *tpi*  | izomeraza triozofosforanowa          |
| *yqiL* | acetylotransferaza acetylokoenzymu A |

Każdemu wariantowi (allelowi) genu przypisany jest numer, a kombinacji
7 numerów alleli, typ sekwencji (ST).

### Wersja Snakemake

## Struktura repozytorium

```
.
├── Snakefile              # definicja potoku (główny plik opisujący potok)
├── config.yml             # ustawienia
├── envs/                  # opisy środowisk Condy
│   ├── powb-blast.yml
│   └── powb-python.yml
├── scripts/               # skrypty wykonujące poszczególne etapy
│   ├── filter.py
│   ├── merge_flt.sh       #Skrypt .sh zostały napisane samemu (nie były ściągnięte z serweru)
│   ├── mlst.py
│   ├── merge_mlst.sh
│   ├── unique.py
│   └── tree.py
├── input/
│   ├── queries/           # sekwencje zapytań
│   ├── alleles.fna        # baza sekwencji alleli (PubMLST)
│   └── bigsdb.tsv         # profile alleli i odpowiadające im ST
└── results/
    └── tree.png           # przykładowa wizualizacja wyniku
```


## Etapy potoku

| Etap         | Opis                                                                 |
|--------------|----------------------------------------------------------------------|
| `blastn`     | wyszukiwanie każdego z 7 genów w każdym genomie                      |
| `filter`     | pozostawienie dopasowań o 100% pokryciu i pełnej długości            |
| `merge_flt`  | połączenie wyników wszystkich genów dla jednego genomu               |
| `mlst`       | przypisanie numerów alleli i ST (baza PubMLST); `-1` gdy brak ST     |
| `merge_mlst` | połączenie wyników wszystkich genomów w jedną tabelę                 |
| `unique`     | wybór jednej połączonej sekwencji dla każdego ST (plik MSA)          |
| `tree`       | drzewo neighbour joining i wykres liczby genomów dla każdego ST      |


## Wymagania

- [Snakemake](https://snakemake.readthedocs.io)
- [Conda](https://docs.conda.io) - środowiska są tworzone automatycznie
  przez Snakemake na podstawie plików z katalogu `envs/`
- opcjonalnie [Apptainer](https://apptainer.org) - do uruchomienia
  potoku w kontenerze (w tym projekcie nie jest używany)

## Dane wejściowe

- `input/queries/*.fna` - sekwencje genów MLST używane jako zapytania
- `input/alleles.fna`, `input/bigsdb.tsv` – pliki bazy danych
  [PubMLST](https://pubmlst.org)
- katalog z genomami (`*.fna.gz`) wskazany w `config.yml`
  (domyślnie `genomes_test`)

## Uruchomienie

Test bez uruchamiania zadań (sprawdzenie poprawności potoku):
Nie trzeba podawać nazwy pliku Snakefile, jeśli w folderze ten plik ma domyślną, niezmienioną nazwę.

```
snakemake -n --sdm conda
```

Uruchomienie na genomach testowych:

```
snakemake --cores 4 --sdm conda
```

Uruchomienie na innym zestawie genomów, bez edycji plików:

```
snakemake --cores 4 --sdm conda --config genomesdir=genomes_all
```

Uruchomienie na ostatecznym zestawie genomów, bez edycji plików:

```
snakemake --cores 4 --sdm conda --config genomesdir=Gordon_et_al_2017_raw_assemblies
```

## Wyniki

| Plik                 | Zawartość                                          |
|----------------------|----------------------------------------------------|
| `output/merged.tsv`  | ST i połączona sekwencja alleli dla każdego genomu |
| `output/unique.fna`  | jedna sekwencja dla każdego ST (FASTA)             |
| `output/tree.newick` | drzewo filogenetyczne w formacie Newick            |
| `output/tree.png`    | wizualizacja drzewa z liczbą genomów na ST         |

Wyniki pośrednie zapisywane są w podkatalogach `output/`, a logi
poszczególnych zadań w katalogu `log/`.

![Drzewo filogenetyczne ST](tree.png)

### Wersja Nextflow

## Struktura katalogów

```
nextflow/
├── main.nf                # definicja potoku Nextflow
├── nextflow.config        # ustawienia i parametry potoku (opcjonalny)
├── bin/                   # skrypty wykonujące poszczególne etapy
│   ├── filter.py
│   ├── mlst.py
│   ├── unique.py
│   └── tree.py
├── images/                # obrazy kontenerów Apptainer
│   ├── powb-blast.sif
│   └── powb-python.sif
├── input/
│   ├── queries.fna        # sekwencje 7 genów MLST w jednym pliku
│   ├── alleles.fna        # baza sekwencji alleli (PubMLST)
│   └── bigsdb.tsv         # profile alleli i odpowiadające im ST
├── genomes_test/          # katalog z genomami testowymi
│   ├── genome1.fna.gz
│   └── genome2.fna.gz
├── work/                  # automatycznie tworzony katalog roboczy
└── results/               # automatycznie tworzony katalog wynikowy
    ├── merged/
    │   └── merged.tsv
    └── tree/
        ├── tree.newick
        └── tree.png
```

Skrypty umieszczone w katalogu `bin/` są automatycznie dostępne
dla procesów Nextflow. Katalogi `work/` i `results/` są tworzone
podczas wykonywania potoku.

## Etapy potoku

| Etap       | Opis                                                               |
|------------|--------------------------------------------------------------------|
| `blastn`   | wyszukiwanie 7 genów MLST w każdym genomie                          |
| `filtres`  | filtrowanie dopasowań na podstawie pokrycia zapytania i długości     |
| `mlst`     | przypisanie numerów alleli i ST (baza PubMLST); `-1` gdy brak ST     |
| `mergeres` | połączenie wyników wszystkich genomów w jedną tabelę                |
| `uniq`     | wybór jednej połączonej sekwencji dla każdego ST (plik MSA)          |
| `tree`     | drzewo neighbour joining w formacie Newick i jako png                |

W odróżnieniu od wersji Snakemake, w wersji Nextflow przeszukiwanie każdego genomu odbywa się z wykorzystaniem pliku queries.fna zawierającego reprezentatywne 
sekwencje wszystkich poszukiwanych fragmentów 7 genów i częściowa agregacja plików po 
etapie filtrowania wyników BLAST nie jest potrzebna. 

Potok wykorzystuje typowanie statyczne Nextflow.

## Wymagania

- [Nextflow](https://www.nextflow.io)
- [Apptainer](https://apptainer.org) – do uruchamiania procesów
  w kontenerach
- obrazy kontenerów znajdujące się w katalogu `images/`:
  - `powb-blast.sif` – środowisko zawierające program BLAST
  - `powb-python.sif` – środowisko zawierające Pythona i wymagane
    biblioteki

## Dane wejściowe

- plik FASTA zawierający sekwencje 7 genów MLST, wskazany przez
  parametr `query`
- `input/alleles.fna`, `input/bigsdb.tsv` – pliki bazy danych
  [PubMLST](https://pubmlst.org)
- katalog ze skompresowanymi genomami (`*.fna.gz`), wskazany
  przez parametr `genomesDir`

## Parametry

| Parametr     | Opis                                              |
|--------------|---------------------------------------------------|
| `query`      | ścieżka do pliku FASTA z sekwencjami zapytań        |
| `genomesDir` | ścieżka do katalogu zawierającego genomy           |
| `qcovs`      | minimalne wymagane procentowe pokrycie zapytania   |

## Uruchomienie

Uruchomienie na genomach testowych:

```
nextflow run main.nf \
    --query input/queries.fna \
    --genomesDir genomes_test \
    --qcovs 100
```

Uruchomienie na innym zestawie genomów, bez edycji plików:

```
nextflow run main.nf \
    --query input/queries.fna \
    --genomesDir genomes_all \
    --qcovs 100
```

Uruchomienie na ostatecznym zestawie genomów:

```
nextflow run main.nf \
    --query input/queries.fna \
    --genomesDir Gordon_et_al_2017_raw_assemblies \
    --qcovs 100
```

## Wyniki

| Plik                        | Zawartość                                   |
|-----------------------------|---------------------------------------------|
| `results/merged/merged.tsv`  | ST i połączona sekwencja alleli dla genomów  |
| `results/tree/tree.newick`   | drzewo filogenetyczne w formacie Newick      |
| `results/tree/tree.png`      | wizualizacja drzewa                          |

Wyniki końcowe publikowane są w dwóch osobnych podkatalogach
katalogu `results/`: `merged/` oraz `tree/`.

Wyniki pośrednie, w tym wyniki BLAST, przefiltrowane dopasowania,
wyniki typowania poszczególnych genomów oraz plik `unique.fna`,
zapisywane są w katalogu roboczym `work/`.

Logi poszczególnych zadań znajdują się w odpowiednich podkatalogach
katalogu `work/`, natomiast główny log potoku zapisywany jest
w pliku `.nextflow.log`.
