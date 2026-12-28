ifeq ($(MESA_DIR),)
ifeq ($($MESA_DIR_INTENTIONALLY_EMPTY),)
  $(error MESA_DIR environment variable is not set)
endif
endif

STAR = star

include $(MESA_DIR)/star/work_standard_makefile

# link GYRE (g-mode periods in run_star_extras)
LOAD_MESA = $(LOAD_EXTRAS1) $(LOAD_MESA_STAR) $(LOAD_GYRE) $(LOAD_EXTRAS)
