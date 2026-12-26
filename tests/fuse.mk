.PHONY: fuse-test
fuse-test: $(BUILD)/test_fuse
$(BUILD)/test_fuse: $(OBJECTS) $(BUILD)/tests/test_fuse.o
	$(FC) $(LDFLAGS) -o $@ $^ $(LIBS)
