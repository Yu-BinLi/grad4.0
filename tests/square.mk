.PHONY: square-bridge
square-bridge: $(BUILD)/test_square_bridge
$(BUILD)/test_square_bridge: $(OBJECTS) $(BUILD)/tests/test_square_bridge.o
	$(FC) $(LDFLAGS) -o $@ $^ $(LIBS)
