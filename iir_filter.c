#include "c/iir_filters/iir_filters.h"

#include <stdio.h>
#include <string.h>
#include <stdlib.h>

#define STR_EQUAL(str1, str2) (strcmp(str1, str2)==0)

#define BUF_LEN 32

enum {
    BUTTERWORTH_LOWPASS,
    BUTTERWORTH_HIGHPASS,
    BUTTERWORTH_BANDPASS
};


bool str_starts_with( char* str, char* start_str ) {
    int str_len = strlen( str );
    int start_str_len = strlen( start_str );

    if( start_str_len > str_len ) {
        return false;
    }

    for( int i = 0; i < start_str_len; i++ ) {
        if( str[i] != start_str[i] ) {
            return false;
        }
    }

    return true;
}

void split_string( char* str, char sep, char* left, char* right, int buf_len ) {
    memset( left, 0, buf_len );
    memset( right, 0, buf_len );

    int str_len = strlen( str );

    int idx = 0;
    int i = 0;
    for( ; i < str_len; i++ ) {
        if( str[i] == sep ) {
            break;
        }
        left[idx++] = str[i];
    }

    i++;
    idx = 0;

    for( ; i < str_len; i++ ) {
        right[idx++] = str[i];
    }
}

double str_to_double( char* str ) {
    int str_len = strlen( str );
    char str_copy[BUF_LEN];
    strncpy( str_copy, str, BUF_LEN );

    switch( str[str_len-1] ) {
        case 'k':
            str_copy[str_len-1] = '\0';
            return strtod( str_copy, NULL ) * 1000.0;

        case 'M':
            str_copy[str_len-1] = '\0';
            return strtod( str_copy, NULL ) * 1000000.0;

        default:
            return strtod( str_copy, NULL );
    }
}


void print_help() {
    printf(
        "\n"
        "iir_filter - Compute the filter coefficients for Butterworth IIR filters\n"
        "------------------------------------------------------------------------\n"
        "\n"
        "SYNTAX:\n"
        "  iir_filter <filter-type> <filter-parameters>\n"
        "\n"
        "Available filter types:\n"
        "  lowpass  : Butterworth low pass filter\n"
        "  highpass : Butterworth high pass filter\n"
        "  bandpass : Butterworth band pass filter\n"
        "             Either with the parameters\n"
        "              - center and bandwidth\n"
        "              - lower and upper\n"
        "\n"
        "\n"
        "PARAMETERS\n"
        "  cutoff=<freq>        : Cutoff frequency in Hz, kHz or MHz\n"
        "  sample_freq=<freq>   : Sampling frequency in Hz, kHz or MHz\n"
        "  degree=<degree>      : Filter degree (at least 2)\n"
        "  center=<freq>        : Center frequency in Hz, kHz or MHz (only for band pass filters)\n"
        "  lower=<freq>         : Lower frequency in Hz, kHz or MHz (only for band pass filters)\n"
        "  upper=<freq>         : Upper frequency in Hz, kHz or MHz (only for band pass filters)\n"
        "  bandwidth=<freq>     : Filter bandwidth in Hz, kHz or MHz (only for band pass filters)\n"
        "\n"
        "Specifying frequencies\n"
        "  kHz  : Use ending 'k' (e.g. cutoff_freq=5.5k)\n"
        "  MHz  : Use ending 'M' (e.g. cutoff_freq=100.4M)\n"
        "If there is no ending after the number, the number is interpreted as Hz\n"
        "\n"
        "\n"
        "EXAMPLES\n"
        "2nd order low pass filter with a cutoff frequency of 5 kHz and a sampling frequency of 48 kHz\n"
        "  ./iir_filter lowpass cutoff=5k sample_freq=48000 degree=2\n"
        "\n"
        "4th order band pass filter with a center frequency of 2 MHz,\n"
        "a bandwidth of 500 Hz and a sampling frequency of 10 MHz\n"
        "  ./iir_filter bandpass center=2.0M bandwidth=500 sample_freq=10M degree=4\n"
        "\n"
    );
}


int main( int argc, char* argv[] ) {
    if( argc < 2 ) {
        printf( "[ERROR] No arguments given\n\n" );
        print_help();
        return -1;
    }

    int filter_type;

    if( STR_EQUAL(argv[1], "lowpass") ) {
        filter_type = BUTTERWORTH_LOWPASS;
    }
    else if( STR_EQUAL(argv[1], "highpass") ) {
        filter_type = BUTTERWORTH_HIGHPASS;
    }
    else if( STR_EQUAL(argv[1], "bandpass") ) {
        filter_type = BUTTERWORTH_BANDPASS;
    }
    else if( STR_EQUAL(argv[1], "help") ) {
        print_help();
        return 0;
    }
    else if( STR_EQUAL(argv[1], "--help") ) {
        print_help();
        return 0;
    }
    else if( STR_EQUAL(argv[1], "-h") ) {
        print_help();
        return 0;
    }
    else {
        printf( "[ERROR] Unknown filter type '%s'\n\n", argv[1] );
        print_help();
        return -1;
    }


    double cutoff_freq, center_freq, bandwidth, sample_freq;
    double lower_freq, upper_freq;
    int degree;
    Filter* filter;

    char left_buf[BUF_LEN], right_buf[BUF_LEN];

    switch( filter_type ) {
        case BUTTERWORTH_LOWPASS:
            if( argc < 5 ) {
                printf( "[ERROR] Too few arguments given\n" );
                printf( "A Butterworth low pass filter needs the following parameters:\n" );
                printf( "- cutoff\n" );
                printf( "- sample_freq\n" );
                printf( "- degree\n" );
                return -1;
            }

            for( int i = 2; i < argc; i++ ) {
                if( str_starts_with(argv[i], "cutoff") ) {
                    split_string( argv[i], '=', left_buf, right_buf, BUF_LEN );
                    cutoff_freq = str_to_double( right_buf );
                }
                else if( str_starts_with(argv[i], "sample_freq") ) {
                    split_string( argv[i], '=', left_buf, right_buf, BUF_LEN );
                    sample_freq = str_to_double( right_buf );
                }
                else if( str_starts_with(argv[i], "degree") ) {
                    split_string( argv[i], '=', left_buf, right_buf, BUF_LEN );
                    degree = (int)str_to_double( right_buf );
                }
                else {
                    printf( "[ERROR] Unknown parameter '%s'\n", argv[i] );
                    return -1;
                }
            }

            butterworth_lowpass( &filter, cutoff_freq, sample_freq, degree );

            break;


        case BUTTERWORTH_HIGHPASS:
            if( argc < 5 ) {
                printf( "[ERROR] Too few arguments given\n" );
                printf( "A Butterworth high pass filter needs the following parameters:\n" );
                printf( "- cutoff\n" );
                printf( "- sample_freq\n" );
                printf( "- degree\n" );
                return -1;
            }

            for( int i = 2; i < argc; i++ ) {
                if( str_starts_with(argv[i], "cutoff") ) {
                    split_string( argv[i], '=', left_buf, right_buf, BUF_LEN );
                    cutoff_freq = str_to_double( right_buf );
                }
                else if( str_starts_with(argv[i], "sample_freq") ) {
                    split_string( argv[i], '=', left_buf, right_buf, BUF_LEN );
                    sample_freq = str_to_double( right_buf );
                }
                else if( str_starts_with(argv[i], "degree") ) {
                    split_string( argv[i], '=', left_buf, right_buf, BUF_LEN );
                    degree = (int)str_to_double( right_buf );
                }
                else {
                    printf( "[ERROR] Unknown parameter '%s'\n", argv[i] );
                    return -1;
                }
            }

            butterworth_highpass( &filter, cutoff_freq, sample_freq, degree );

            break;


        case BUTTERWORTH_BANDPASS:
            if( argc < 6 ) {
                printf( "[ERROR] Too few arguments given\n" );
                printf( "A Butterworth band pass filter needs the following parameters:\n" );
                printf( "- center, bandwidth, sample_freq, degree\n" );
                printf( "OR\n" );
                printf( "- lower, upper, sample_freq, degree\n" );
                return -1;
            }

            bool from_to = false;

            for( int i = 2; i < argc; i++ ) {
                if( str_starts_with(argv[i], "center") ) {
                    if( from_to ) {
                        printf(
                            "[ERROR] 'center' is an invalid argument if you use\n"
                            "        the range based band pass filter creation with\n"
                            "        'lower' and 'upper'\n"
                        );
                        return -1;
                    }
                    split_string( argv[i], '=', left_buf, right_buf, BUF_LEN );
                    center_freq = str_to_double( right_buf );
                }
                else if( str_starts_with(argv[i], "bandwidth") ) {
                    if( from_to ) {
                        printf(
                            "[ERROR] 'bandwidth' is an invalid argument if you use\n"
                            "        the range based band pass filter creation with\n"
                            "        'lower' and 'upper'\n"
                        );
                        return -1;
                    }
                    split_string( argv[i], '=', left_buf, right_buf, BUF_LEN );
                    bandwidth = str_to_double( right_buf );
                }
                else if( str_starts_with(argv[i], "lower") ) {
                    from_to = true;
                    if( !from_to ) {
                        printf(
                            "[ERROR] 'lower' is an invalid argument if you use\n"
                            "        the width based band pass filter creation with\n"
                            "        'center' and 'bandwidth'\n"
                        );
                        return -1;
                    }
                    split_string( argv[i], '=', left_buf, right_buf, BUF_LEN );
                    lower_freq = str_to_double( right_buf );
                }
                else if( str_starts_with(argv[i], "upper") ) {
                    from_to = true;
                    if( !from_to ) {
                        printf(
                            "[ERROR] 'upper' is an invalid argument if you use\n"
                            "        the width based band pass filter creation with\n"
                            "        'center' and 'bandwidth'\n"
                        );
                        return -1;
                    }
                    split_string( argv[i], '=', left_buf, right_buf, BUF_LEN );
                    upper_freq = str_to_double( right_buf );
                }
                else if( str_starts_with(argv[i], "sample_freq") ) {
                    split_string( argv[i], '=', left_buf, right_buf, BUF_LEN );
                    sample_freq = str_to_double( right_buf );
                }
                else if( str_starts_with(argv[i], "degree") ) {
                    split_string( argv[i], '=', left_buf, right_buf, BUF_LEN );
                    degree = (int)str_to_double( right_buf );
                }
                else {
                    printf( "[ERROR] Unknown parameter '%s'\n", argv[i] );
                    return -1;
                }
            }

            if( !from_to )
                butterworth_bandpass( &filter, center_freq, bandwidth, sample_freq, degree );
            else
                butterworth_bandpass_from_to( &filter, lower_freq, upper_freq, sample_freq, degree );

            break;
    }


    print_filter( filter );
    destroy_filter( filter );

    return 0;
}
