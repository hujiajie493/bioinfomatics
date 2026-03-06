CC = gcc
CFLAGS = -Wall -O3 -fPIC
LDFLAGS = -shared
TARGET = libxcms.so
OBJS = binners.o xcms.o util.o fastMatch.o mzClust_hclust.o mzROI.o

all: $(TARGET)

$(TARGET): $(OBJS)
	$(CC) $(LDFLAGS) -o $@ $^

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

clean:
	rm -f $(OBJS) $(TARGET)

.PHONY: all clean