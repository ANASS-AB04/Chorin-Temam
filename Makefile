FF  ?= FreeFem++-nw
PY  ?= python3
RES ?= results

SHELL := /bin/bash
.SHELLFLAGS := -o pipefail -c
.PHONY: help tests infsup etude regul etape3 maillage fin partie2 figures rapport clean

help:
	@echo "make tests      tests unitaires (4 s)"
	@echo "make infsup     Q1 : constante inf-sup selon le maillage"
	@echo "make etape3     Q2 : variantes de l'etape 3"
	@echo "make etude      Q4, Q5, Q6 : n = 32, Re = 100 400 1000, quatre pas de temps"
	@echo "make regul      Q5 : couvercle regularise"
	@echo "make maillage   Q4 : influence de h (Re = 100)"
	@echo "make fin        Q3, Q4 : n = 64, dt = 0.01, Re = 100 400 1000"
	@echo "make -j3 partie2    tous les calculs de la partie 2, trois a la fois"
	@echo "make figures    figures et tableaux (a relancer quand on veut : ce qui manque est saute)"
	@echo "make rapport    compile rapport/rapport.tex"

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

figures:
	$(PY) scripts/plots.py

rapport:
	cd rapport && pdflatex -interaction=nonstopmode -halt-on-error rapport.tex > /dev/null && pdflatex -interaction=nonstopmode -halt-on-error rapport.tex > /dev/null && echo "rapport/rapport.pdf"

clean:
	@echo "Pour tout effacer : rm -rf results figures"
