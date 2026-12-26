.PHONY: four-test
four-test: $(BUILD)/test_four
$(BUILD)/test_four: $(OBJECTS) $(BUILD)/tests/test_four.o
	$(FC) $(LDFLAGS) -o $@ $^ $(LIBS)
