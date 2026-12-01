all: iir_filter

iir_filter: iir_filter.c c/iir_filters/iir_filters.c c/iir_filters/iir_filters.h
	gcc iir_filter.c c/iir_filters/iir_filters.c -o iir_filter -lm

clean:
	rm iir_filter
