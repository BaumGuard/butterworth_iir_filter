package iir_filters;

public record Complex( double re, double im ) {
    public double real() {
        return re;
    }
    public double imag() {
        return im;
    }

    public Complex add( Complex z ) {
        return new Complex( this.re+z.re, this.im+z.im );
    }

    public Complex subtract( Complex z ) {
        return new Complex( this.re-z.re, this.im-z.im );
    }

    public Complex multiply( Complex z ) {
        return new Complex(
            this.re*z.re-this.im*z.im,
            this.re*z.im+this.im*z.re
        );
    }

    public Complex divide( Complex z ) {
        double denom = z.re*z.re + z.im*z.im;
        return new Complex(
            (this.re*z.re+this.im*z.im)/denom,
            (-this.re*z.im+this.im*z.re)/denom
        );
    }


    public Complex add( double n ) {
        return new Complex( this.re+n, this.im );
    }

    public Complex subtract( double n ) {
        return new Complex( this.re-n, this.im );
    }

    public Complex multiply( double n ) {
        return new Complex( this.re*n, this.im*n );
    }

    public Complex divide( double n ) {
        return new Complex( this.re/n, this.im/n );
    }


    public double norm() {
        return Math.sqrt( this.re*this.re + this.im*this.im );
    }
    public double arg() {
        return Math.atan2( this.im, this.re );
    }
    public Complex sqrt() {
        double r_sqrt = Math.sqrt( this.norm() );
        double phi = this.arg();
        return new Complex( r_sqrt*Math.cos(phi/2.0), r_sqrt*Math.sin(phi/2.0) );
    }
    public Complex exp() {
        double ea = Math.pow( Math.E, this.re );
        return new Complex( ea*Math.cos(this.im), ea*Math.sin(this.im) );
    }
    public Complex pow( int n ) {
        Complex z = new Complex( this.re, this.im );
        Complex local = new Complex( this.re, this.im );

        for( int i = 0; i < n-1; i++ ) {
            z = z.multiply( local );
        }

        return z;
    }


    public Complex minus() {
        return new Complex( -this.re, -this.im );
    }


    public static final Complex I = new Complex( 0.0, 1.0 );
    public static final Complex ZERO = new Complex( 0.0, 0.0 );
    public static final Complex ONE = new Complex( 1.0, 0.0 );
}
