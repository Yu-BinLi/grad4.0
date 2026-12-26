# In the isolated source tree use make -f makefile -f tests/trial_splits.mk trial-splits L=3 BASE=3 D=2 DC=4
.PHONY: trial-splits
trial-splits: $(BUILD)/test_trial_splits
$(BUILD)/test_trial_splits: $(OBJECTS) $(BUILD)/tests/test_trial_splits.o
	$(FC) $(LDFLAGS) -o $@ $^ $(LIBS)
