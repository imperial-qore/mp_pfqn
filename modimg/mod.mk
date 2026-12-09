# The multi-modular mode (--mod) of a rational solver (modimg/README.md).
# Included by the solver's Makefile, which sets
#   MODNAME  name in messages (the solver's own name)
#   LABEL    label of the elapsed-time line
#   IMAGE    image entry point defined in the solver's main.c under -DMODIMAGE
#   MODMAIN  --mod entry point, called by the solver's main()
#   DRV      gdrv (normalizing constants) or mdrv (marginal probabilities)
#   BMAX     1 if the solver takes --bmax
#   NEED_R2  1 if the solver needs at least two classes
#   IMGSRCS  every source of the solver that touches mpq_t
#   IMGINC   extra -I flags for them
# and adds $(MODOBJS) to its link line.  The image sources are compiled a
# second time against zq_shim.h into img/ and linked into one relocatable
# object with only $(IMAGE) left global, so they cannot clash with the
# solver's own rational objects.

# the including Makefile's own first target stays the default
.DEFAULT_GOAL := all

MODBASE = -g -O3 -I../deps/local/include -I. -I../include/ -I../zpla/ -I../gmpla/ -I../util/ -I../modimg/ -Wall
IMGFLAGS = $(MODBASE) $(IMGINC) -DMODIMAGE -include ../modimg/zq_shim.h -Dmain=modimg_rational_main \
           -Wno-unused-function -Wno-unused-variable -Wno-unused-but-set-variable -Wno-unknown-pragmas

imgobj = img/$(subst /,_,$(subst ../,,$(1:.c=.o)))
IMGOBJS = $(foreach s,$(IMGSRCS),$(call imgobj,$(s)))
MODOBJS = mod_drv.o img/image.o ../modimg/moddrv.o ../modimg/zq_shim.o ../zpla/zpla.o

define IMGRULE
$(call imgobj,$(1)): $(1) ../modimg/zq_shim.h ../modimg/modimg.h ../util/util.h
	@mkdir -p img
	$$(CC) $$(IMGFLAGS) -c $$< -o $$@
endef
$(foreach s,$(IMGSRCS),$(eval $(call IMGRULE,$(s))))

img/image.o: $(IMGOBJS)
	ld -r -o img/image_all.o $(IMGOBJS)
	objcopy --keep-global-symbol=$(IMAGE) img/image_all.o $@

mod_drv.o: ../modimg/$(DRV).c ../modimg/moddrv.h ../modimg/modimg.h
	$(CC) $(MODBASE) -DMD_NAME='"$(MODNAME)"' -DMD_LABEL='"$(LABEL)"' -DMD_IMAGE=$(IMAGE) \
	      -DMD_MAIN=$(MODMAIN) -DMD_BMAX=$(BMAX) -DMD_NEED_R2=$(NEED_R2) -c $< -o $@

../modimg/moddrv.o ../modimg/zq_shim.o: ../modimg/moddrv.c ../modimg/zq_shim.c ../modimg/moddrv.h ../modimg/modimg.h
	$(MAKE) -C ../modimg

../zpla/zpla.o:
	$(MAKE) -C ../zpla

modclean:
	/bin/rm -f img/*.o mod_drv.o
