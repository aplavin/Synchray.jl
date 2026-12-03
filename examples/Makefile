SCRIPTS = simple_objects.jl jets.jl jet_timedep.jl jet_polarization.jl colored_objects.jl combined_medium.jl

all: $(SCRIPTS)

$(SCRIPTS):
	julia --project=. $@

.PHONY: all $(SCRIPTS)
