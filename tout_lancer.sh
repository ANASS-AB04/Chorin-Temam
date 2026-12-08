#!/usr/bin/env bash
# TP4 : lance tous les calculs, puis les figures, les tableaux et le rapport.
#
#   ./tout_lancer.sh            tout (environ 2 h avec 3 processus)
#   ./tout_lancer.sh -j 4       nombre de calculs en parallele (3 par defaut)
#   ./tout_lancer.sh --rapide   seulement tests + figures + rapport (aucun calcul)
#
# Pour fermer le terminal pendant les calculs :
#   nohup ./tout_lancer.sh > lancement.log 2>&1 &      puis   tail -f lancement.log
#
# On peut interrompre (Ctrl-C) et relancer : les calculs deja termines ne sont pas refaits.
# Journal : results/lancement_<date>.log ; erreurs d'un calcul : results/<nom>/log.txt

set -o pipefail
cd "$(dirname "$0")"

J=3
RAPIDE=0
while [ $# -gt 0 ]; do
    case "$1" in
        -j) J="$2"; shift 2 ;;
        --rapide) RAPIDE=1; shift ;;
        *) echo "option inconnue : $1"; exit 2 ;;
    esac
done

mkdir -p results
JOURNAL="results/lancement_$(date +%Y%m%d_%H%M).log"
exec > >(tee -a "$JOURNAL") 2>&1

debut=$(date +%s)
etape() {
    local nom="$1"; shift
    local t0=$(date +%s)
    echo
    echo "=== $(date +%H:%M:%S)  $nom"
    if "$@"; then
        echo "=== $nom : termine en $(( ($(date +%s) - t0) / 60 )) min"
    else
        echo "=== $nom : ECHEC (voir ci-dessus et results/<nom>/log.txt)"
        echo "Corriger puis relancer ./tout_lancer.sh : ce qui est fini ne sera pas refait."
        exit 1
    fi
}

for prog in FreeFem++-nw python3 make; do
    command -v "$prog" > /dev/null || { echo "$prog introuvable"; exit 1; }
done
python3 -c "import numpy, matplotlib" || { echo "il faut numpy et matplotlib"; exit 1; }

etape "tests unitaires" make tests

if [ "$RAPIDE" -eq 0 ]; then
    etape "partie 2 : Chorin-Temam (environ 40 min)"            make -k -j "$J" partie2
    etape "partie 3 : couple, solution manufacturee (environ 1 h)" make -k -j "$J" partie3
    # le banc de temps tourne seul, sinon les temps mesures sont faux
    etape "partie 3 : temps de calcul, machine au repos (environ 10 min)" make bench
fi

etape "figures et tableaux" make figures
etape "rapport" make rapport

echo
echo "Tout est fini en $(( ($(date +%s) - debut) / 60 )) min."
echo "  figures      : figures/*.png"
echo "  tableaux     : results/tables/*.tex"
echo "  rapport      : rapport/rapport.pdf"
echo "  ce journal   : $JOURNAL   (a m'envoyer, avec results/ et figures/)"
