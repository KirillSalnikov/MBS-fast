# Use with make -C cpu -f Makefile -f ../experiments/po_tmatrix/probe.mk po_jones
PROBE := ../experiments/po_tmatrix
PO_OBJS := $(filter-out $(OBJDIR)/src/main.o,$(OBJECTS))
.PHONY: po_jones
po_jones: $(PROBE)/po_jones $(PROBE)/po_synthesis.so
$(PROBE)/po_jones: $(PROBE)/po_jones.cpp $(PO_OBJS) $(PROBE)/probe.mk $(PROBE)/po_simd.h $(PROBE)/po_particle.h $(SRC_DIR)/handler/HandlerPO_fast.h
	$(CXX) $(CXXFLAGS) $(INCLUDES) $(filter %.cpp %.o,$^) -o $@ $(LDFLAGS)

$(PROBE)/po_synthesis.so: $(PROBE)/po_synthesis.cpp $(PROBE)/probe.mk
	$(CXX) $(CXXFLAGS) -fPIC -shared $< -o $@ -lm
