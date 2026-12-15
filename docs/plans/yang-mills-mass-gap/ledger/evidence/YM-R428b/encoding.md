# YM-R428b. Serialization correction

The first producer multiplied the common CSV scale by an additional
q^(2mL) relative to the registered scale. The primary decoder agreed
with that incorrect encoding. The blind check rejected all five scaled
fields in all 48 rows. Its normalized rational output already matched all
48 lines byte for byte. Restore the registered scale in both the producer
and its decoder and rerun both programs, comparing every normalized field
against the initial file. Keep the failed check and initial data. No
physical input, test, threshold or prediction changes.
