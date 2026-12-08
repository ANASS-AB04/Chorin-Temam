FF  ?= FreeFem++-nw
PY  ?= python3
RES ?= results

SHELL := /bin/bash
.SHELLFLAGS := -o pipefail -c
.PHONY: help tests infsup etude regul etape3 maillage fin partie2 couple maillage3 mms bench solveurs incr partie3 figures rapport zip clean

help:
	@echo "make tests      tests unitaires (4 s)"
	@echo "make infsup     Q1 : constante inf-sup selon le maillage"
	@echo "make etape3     Q2 : variantes de l'etape 3"
	@echo "make etude      Q4, Q5, Q6 : n = 32, Re = 100 400 1000, quatre pas de temps"
	@echo "make regul      Q5 : couvercle regularise"
	@echo "make maillage   Q4 : influence de h (Re = 100)"
	@echo "make fin        Q3, Q4 : n = 64, dt = 0.01, Re = 100 400 1000"
	@echo "make -j3 partie2    tous les calculs de la partie 2, trois a la fois"
	@echo "make couple     P3 Q3 Q5 Q6 Q7 : schema couple, n = 32 (dt = 0.04, 0.02) et n = 64 (dt = 0.05)"
	@echo "make maillage3  P3 Q7 : couple stationnaire, Re = 100, n = 16 a 128"
	@echo "make mms        P3 Q7 : solution manufacturee, ordres en temps et en espace"
	@echo "make bench      P3 Q8 Q9 : temps par pas, A LANCER SEUL (sans -j, rien d'autre en cours)"
	@echo "make solveurs   P3 Q9 (facultatif) : GMRES preconditionne par blocs"
	@echo "make incr       extension : Chorin-Temam incremental, Re = 1000"
	@echo "make -j3 partie3    couple maillage3 mms solveurs incr (pas bench)"
	@echo "make figures    figures et tableaux (a relancer quand on veut : ce qui manque est saute)"
	@echo "make rapport    compile rapport/rapport.tex"
	@echo "make zip        archive a rendre : README, rapport, figures, code, resultats (sans Plan.md, CLAUDE.md ni grilles de champs)"

# Un calcul : $(1) = etiquette, $(2) = options de cavite.edp. Deja fait => non relance.
define CALCUL
$(RES)/$(1)/resume.txt:
	@mkdir -p $(RES)/$(1)
	@echo "debut  $(1)"
	@$(FF) -v 0 src/cavite.edp $(2) -out $(RES)/$(1) > $(RES)/$(1)/log.txt 2>&1 \
	  && echo "fini   $(1)" || { echo "ECHEC  $(1) : voir $(RES)/$(1)/log.txt"; exit 1; }
endef

RES_T_100 := 20
RES_T_400 := 50
RES_T_1000 := 100
REYNOLDS := 100 400 1000
DTS := 0.04 0.02 0.01 0.005

$(foreach r,$(REYNOLDS),$(foreach d,$(DTS),$(eval $(call CALCUL,Re$(r)_n32_dt$(d),-Re $(r) -n 32 -dt $(d) -T $(RES_T_$(r))))))
$(foreach r,$(REYNOLDS),$(eval $(call CALCUL,Re$(r)_n64_dt0.01,-Re $(r) -n 64 -dt 0.01 -T $(RES_T_$(r)))))
$(foreach d,$(DTS),$(eval $(call CALCUL,Re100_n32_dt$(d)_regul,-Re 100 -n 32 -dt $(d) -T 20 -regul 1)))
$(foreach m,16 48,$(eval $(call CALCUL,Re100_n$(m)_dt0.01,-Re 100 -n $(m) -dt 0.01 -T 20)))
$(foreach e,2 3,$(eval $(call CALCUL,Re100_n32_dt0.02_etape3-$(e),-Re 100 -n 32 -dt 0.02 -T 20 -etape3 $(e))))

# ---------------------------------------------------------------- partie 3
$(foreach r,$(REYNOLDS),$(foreach d,0.04 0.02,$(eval $(call CALCUL,Re$(r)_n32_dt$(d)_couple,-methode 1 -Re $(r) -n 32 -dt $(d) -T $(RES_T_$(r))))))
$(foreach r,$(REYNOLDS),$(eval $(call CALCUL,Re$(r)_n64_dt0.05_couple,-methode 1 -Re $(r) -n 64 -dt 0.05 -T $(RES_T_$(r)))))
$(eval $(call CALCUL,Re100_n32_dt0.02_regul_couple,-methode 1 -Re 100 -n 32 -dt 0.02 -T 20 -regul 1))
$(foreach m,16 32 48 64 128,$(eval $(call CALCUL,Re100_n$(m)_dt0.5_couple,-methode 1 -Re 100 -n $(m) -dt 0.5 -T 40)))
$(foreach d,0.04 0.02,$(eval $(call CALCUL,Re1000_n32_dt$(d)_incr,-methode 2 -Re 1000 -n 32 -dt $(d) -T 100)))

MMS_T := $(foreach m,0 1,$(RES)/mms/temps_m$(m)_n64.txt)
MMS_E := $(foreach k,8 16 32 64,$(RES)/mms/espace_m1_dt1_n$(k).txt $(RES)/mms/espace_m0_dt0.01_n$(k).txt $(RES)/mms/espace_m0_dt0.0025_n$(k).txt)
$(RES)/mms/temps_m%_n64.txt:
	$(FF) -v 0 src/mms.edp -methode $* -mode 0 -n 64
$(RES)/mms/espace_m1_dt1_n%.txt:
	$(FF) -v 0 src/mms.edp -methode 1 -mode 1 -n $* -dt 1
$(RES)/mms/espace_m0_dt0.01_n%.txt:
	$(FF) -v 0 src/mms.edp -methode 0 -mode 1 -n $* -dt 0.01
$(RES)/mms/espace_m0_dt0.0025_n%.txt:
	$(FF) -v 0 src/mms.edp -methode 0 -mode 1 -n $* -dt 0.0025

tests:
	$(FF) -v 0 src/tests.edp

infsup:
	$(FF) -v 0 src/infsup.edp

etude:    $(foreach r,$(REYNOLDS),$(foreach d,$(DTS),$(RES)/Re$(r)_n32_dt$(d)/resume.txt))
regul:    $(foreach d,$(DTS),$(RES)/Re100_n32_dt$(d)_regul/resume.txt)
etape3:   $(RES)/Re100_n32_dt0.02/resume.txt $(foreach e,2 3,$(RES)/Re100_n32_dt0.02_etape3-$(e)/resume.txt)
maillage: $(foreach m,16 32 48 64,$(RES)/Re100_n$(m)_dt0.01/resume.txt)
fin:      $(foreach r,$(REYNOLDS),$(RES)/Re$(r)_n64_dt0.01/resume.txt)
partie2:  infsup etape3 etude regul maillage fin

couple:    $(foreach r,$(REYNOLDS),$(foreach t,n32_dt0.04 n32_dt0.02 n64_dt0.05,$(RES)/Re$(r)_$(t)_couple/resume.txt)) \
           $(RES)/Re100_n32_dt0.02_regul_couple/resume.txt
maillage3: $(foreach m,16 32 48 64 128,$(RES)/Re100_n$(m)_dt0.5_couple/resume.txt)
mms:       $(MMS_T) $(MMS_E)
incr:      $(foreach d,0.04 0.02,$(RES)/Re1000_n32_dt$(d)_incr/resume.txt)
partie3:   couple maillage3 mms solveurs incr

# volontairement sequentiel : les temps CPU ne valent que machine au repos
bench:
	for k in 16 32 48 64 96 128; do $(FF) -v 0 src/bench.edp -n $$k || exit 1; done

solveurs: $(RES)/solveurs/iterations.txt
$(RES)/solveurs/iterations.txt:
	$(FF) -v 0 src/solveurs.edp

figures:
	$(PY) scripts/plots.py

rapport:
	cd rapport && pdflatex -interaction=nonstopmode -halt-on-error rapport.tex > /dev/null && pdflatex -interaction=nonstopmode -halt-on-error rapport.tex > /dev/null && echo "rapport/rapport.pdf"

# Archive a rendre : rapport (pdf et tex), figures, code (src, scripts, Makefile, tout_lancer.sh)
# et resultats, avec README.md. Exclus : Plan.md, CLAUDE.md, et les grilles champs_*.txt et divw.txt
# (environ 320 Mo, les figures en sont tirees).
NOM_ZIP ?= TP4_Chorin-Temam
zip:
	@test -f rapport/rapport.pdf || { echo "rapport/rapport.pdf absent : lancer make rapport"; exit 1; }
	@rm -f "$(NOM_ZIP).zip"
	@zip -rq "$(NOM_ZIP).zip" README.md rapport/rapport.pdf rapport/rapport.tex figures src scripts Makefile tout_lancer.sh $(RES) \
	  -x 'Plan.md' 'CLAUDE.md' '*/champs_*.txt' '*/divw.txt' '*__pycache__*'
	@echo "$(NOM_ZIP).zip : $$(du -h $(NOM_ZIP).zip | cut -f1), $$(unzip -l $(NOM_ZIP).zip | tail -1 | awk '{print $$2}') fichiers"

clean:
	@echo "Pour tout effacer : rm -rf results figures"
