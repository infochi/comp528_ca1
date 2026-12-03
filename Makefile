CC      = gcc
CFLAGS  = -O3 -Wall -Wextra -std=gnu99
# file_reader.c calls product() before declaring it this then silences the diagnostic
READER_FLAGS = -Wno-implicit-function-declaration

gccserial: main_serial.c file_reader.c
	$(CC) $(CFLAGS) $(READER_FLAGS) -fopenmp main_serial.c file_reader.c -o gccserial -lm

gccshared: main_shared.c file_reader.c
	$(CC) $(CFLAGS) $(READER_FLAGS) -fopenmp main_shared.c file_reader.c -o gccshared -lm

clean:
	rm -f gccserial gccshared
