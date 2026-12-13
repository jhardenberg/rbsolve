# Build rules for rbsolve, shared by Makefile and Makefile.macos.
# Compiler settings are in those files; this one is included by them.
#
# Objects go in two separate directories, so the MPI solver and the
# serial tools can be built side by side without a "make clean":
#
#   $(BUILD)/mpi   compiled with $(MPIF77COMP)        -> rb
#   $(BUILD)/ser   compiled with $(F77COMP) -DNOMPI   -> tools, rb_ser
#
# Executables are written in the current (src) directory.
# The sources of the tools are in ../tools.

BUILD   ?= ../build
MPIDIR   = $(BUILD)/mpi
SERDIR   = $(BUILD)/ser

# What plain "make" builds: rb (MPI) or rb_ser (serial)
DEFAULT ?= rb

vpath %.F ../tools

# All objects are rebuilt when a header changes
HEADERS  = $(wildcard *.h)

# -I. lets the tools in ../tools find config.h and param.h
FCFLAGS  = $(CFLAGS) $(NCFLAGS) -I.

# Compiler used by the MPICH wrappers
MPICH_F77       = $(F77COMP)
MPICH_F77LINKER = $(F77COMP)
export MPICH_F77
export MPICH_F77LINKER

# ---------------------------------------------------------------------
# Solver
# ---------------------------------------------------------------------

NAVIER_OBJ = boundary.o build_star.o conv.o crea_df.o \
             crea_e.o diffus.o fourier1.o \
             fourier2.o tn_prinf_helmp.o prinf_helmp.o \
             tn_prinf_helmu.o prinf_helmu.o prinf_influence.o \
             main.o mpitools.o poiss_im.o punti.o salva.o salva_nc.o \
             tn_poiss.o \
             tools.o tridiagmpi.o velocita.o farg.o \
             crea_df_prinf.o crea_e_prinf.o

# ---------------------------------------------------------------------
# Tools (always serial). One object list per tool.
# ---------------------------------------------------------------------

TOOLS = inicond inicondsalt nusselt sectionh sectionv sectionp \
        prof profvar profmean pdf cfl anomaly vort vort3d \
        kmax spectrumh coherence convertbov

F1 = fourier1.o fourier1_tmpt.o tools.o salva.o

inicond_OBJ     = inicond.o tools.o salva.o salva_nc.o fourier1.o \
                  fourier2.o ran2.o punti.o boundary.o
inicondsalt_OBJ = inicondsalt.o tools.o salva.o ran2.o punti.o \
                  boundary.o farg.o
nusselt_OBJ     = nusselt.o $(F1) punti.o
sectionh_OBJ    = sectionh.o $(F1)
sectionv_OBJ    = sectionv.o $(F1)
sectionp_OBJ    = sectionp.o $(F1)
prof_OBJ        = prof.o $(F1) farg.o
profvar_OBJ     = profvar.o $(F1) farg.o
profmean_OBJ    = profmean.o $(F1) punti.o farg.o
pdf_OBJ         = pdf.o $(F1)
cfl_OBJ         = cfl.o $(F1) punti.o
anomaly_OBJ     = anomaly.o $(F1) punti.o
vort_OBJ        = vort.o $(F1)
vort3d_OBJ      = vort3d.o $(F1) punti.o
kmax_OBJ        = kmax.o tools.o salva.o
spectrumh_OBJ   = spectrumh.o tools.o salva.o
coherence_OBJ   = coherence.o tools.o salva.o
convertbov_OBJ  = convertbov.o $(F1)

# ---------------------------------------------------------------------
# Targets
# ---------------------------------------------------------------------

.PHONY: all mpi serial tools clean

all: $(DEFAULT)

mpi: rb

serial: rb_ser

tools: $(TOOLS)

rb: $(addprefix $(MPIDIR)/,$(NAVIER_OBJ))
	$(MPIF77COMP) $(CFLAGS) -o $@ $^ $(LDFLAGS) $(NCLDFLAGS)

rb_ser: $(addprefix $(SERDIR)/,$(NAVIER_OBJ))
	$(LINKER) $(CFLAGS) -o $@ $^ $(LDFLAGS) $(NCLDFLAGS)

define TOOL_RULE
$(1): $$(addprefix $$(SERDIR)/,$$($(1)_OBJ))
	$$(LINKER) $$(CFLAGS) -o $$@ $$^ $$(LDFLAGS) $$(NCLDFLAGS)
endef
$(foreach t,$(TOOLS),$(eval $(call TOOL_RULE,$(t))))

$(MPIDIR)/%.o: %.F $(HEADERS) | $(MPIDIR)
	$(MPIF77COMP) $(FCFLAGS) -c $< -o $@

$(SERDIR)/%.o: %.F $(HEADERS) | $(SERDIR)
	$(F77COMP) $(FCFLAGS) -DNOMPI -c $< -o $@

$(MPIDIR) $(SERDIR):
	mkdir -p $@

clean:
	-rm -f $(MPIDIR)/*.o $(SERDIR)/*.o
	-rm -f rb rb_ser $(TOOLS) core
