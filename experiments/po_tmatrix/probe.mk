# Use with make -C cpu -f Makefile -f ../experiments/po_tmatrix/probe.mk po_jones
PROBE := ../experiments/po_tmatrix
PO_OBJS := $(filter-out $(OBJDIR)/src/main.o,$(OBJECTS))
.PHONY: po_jones
po_jones: $(PROBE)/po_jones $(PROBE)/po_synthesis.so
$(PROBE)/po_jones: $(PROBE)/po_field.h $(PROBE)/path_pairs.h $(PROBE)/po_jones.cpp $(PO_OBJS) $(PROBE)/probe.mk $(PROBE)/po_simd.h $(PROBE)/po_particle.h $(SRC_DIR)/handler/HandlerPO_fast.h
	$(CXX) $(CXXFLAGS) $(INCLUDES) $(filter %.cpp %.o,$^) -o $@ $(LDFLAGS)

$(PROBE)/po_synthesis.so: $(PROBE)/po_synthesis.cpp $(PROBE)/probe.mk
	$(CXX) $(CXXFLAGS) -fPIC -shared $< -o $@ -lm


# CPU-only, separate binary. Production geometrical tracing remains unchanged.
PO_INTERIOR_OBJS := $(filter-out $(OBJDIR)/src/scattering/ScatteringConvex.o $(OBJDIR)/src/scattering/ScatteringNonConvex.o,$(PO_OBJS))
.PHONY: po_volume po_fresnel
po_volume: $(PROBE)/po_volume
po_fresnel: $(PROBE)/po_fresnel
$(PROBE)/po_fresnel: PO_LAW := -DPO_FRESNEL
$(PROBE)/po_fresnel: $(PROBE)/po_flux.cpp $(PROBE)/path_pairs.h
$(PROBE)/po_volume $(PROBE)/po_fresnel: $(PROBE)/po_field.h $(PROBE)/po_jones.cpp $(SRC_DIR)/scattering/ScatteringConvex.cpp $(SRC_DIR)/scattering/ScatteringNonConvex.cpp $(PO_INTERIOR_OBJS) $(PROBE)/probe.mk $(PROBE)/po_volume.h $(PROBE)/po_simd.h $(PROBE)/po_particle.h $(SRC_DIR)/scattering/PoVolumeTrace.h $(SRC_DIR)/scattering/PoEdgePower.h $(SRC_DIR)/handler/HandlerPO_fast.h
	$(CXX) $(CXXFLAGS) -DPO_INTERIOR $(PO_LAW) $(INCLUDES) $(filter %.cpp %.o,$^) -o $@ $(LDFLAGS)
