package org.jlab.rec.ahdc.KalmanFilter;
public class EnergyCheck {
 public static void main(String[] args) {
   RungeKutta4.checkEnergy(3,4,5);
   RungeKutta4.checkEnergy(3,4,4);
   for(double[] t:new double[][]{{3,3.99},{0,5},{3,-6},{3,Double.NaN},{3,Double.POSITIVE_INFINITY},{Double.NaN,5}}){
    try {RungeKutta4.checkEnergy(t[0],4,t[1]); throw new AssertionError();} catch(ArithmeticException ok){}
   }
   System.out.println("PASS energy checks");
 }
}