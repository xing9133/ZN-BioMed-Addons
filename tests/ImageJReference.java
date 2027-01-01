// Actual ImageJ 1.x reference API; launch with Java 17+ and pinned ij.jar.
// Strict > integer threshold; no display scaling or intensity calibration.
import ij.IJ;
import ij.ImagePlus;
import ij.gui.Roi;
import ij.io.FileSaver;
import ij.io.Opener;
import ij.measure.Measurements;
import ij.measure.ResultsTable;
import ij.plugin.ImageCalculator;
import ij.plugin.filter.ParticleAnalyzer;
import ij.plugin.filter.ThresholdToSelection;
import ij.process.ByteProcessor;
import ij.process.BinaryProcessor;
import ij.process.ImageProcessor;
import ij.process.ImageStatistics;

class ImageJReference {
    static ImagePlus open(String path) {
        ImagePlus imp=new Opener().openImage(path);
        if(imp==null || imp.getStackSize()!=1 || (imp.getBitDepth()!=8 && imp.getBitDepth()!=16))
            throw new IllegalArgumentException("Expected one 8/16-bit plane");
        return imp;
    }
    static ImagePlus mask(ImagePlus imp,int t) {
        ImageProcessor ip=imp.getProcessor().duplicate();
        ByteProcessor bp=new ByteProcessor(ip.getWidth(),ip.getHeight());
        int max=imp.getBitDepth()==8?255:65535;
        if(t<max){
            ip.setThreshold(t+1,max,ImageProcessor.NO_LUT_UPDATE);
            Roi r=new ThresholdToSelection().convert(ip);
            if(r!=null){bp.setValue(255);bp.fill(r);}
        }
        return new ImagePlus("mask",bp);
    }
    static long count(ImagePlus m) {return m.getProcessor().getHistogram()[255];}
    static double mean(ImagePlus imp,ImagePlus mask) {
        ImageProcessor ip=imp.getProcessor().duplicate();
        if(mask!=null) {
            if(count(mask)==0)return Double.NaN;
            ImageProcessor mp=mask.getProcessor().duplicate();
            mp.setThreshold(255,255,ImageProcessor.NO_LUT_UPDATE);
            ip.setRoi(new ThresholdToSelection().convert(mp));
        }
        return ImageStatistics.getStatistics(ip,Measurements.MEAN,null).mean;
    }
    static int particles(ImagePlus m) {
        if(count(m)==0)return 0;
        ImagePlus p=m.duplicate();
        p.getProcessor().setThreshold(255,255,ImageProcessor.NO_LUT_UPDATE);
        ResultsTable rt=new ResultsTable();
        ParticleAnalyzer pa=new ParticleAnalyzer(0,Measurements.AREA,rt,1,Double.POSITIVE_INFINITY);
        if(!pa.analyze(p))throw new IllegalStateException("ParticleAnalyzer failed");
        return rt.size();
    }
    static void out(String key,double val){System.out.println(key+"="+val);}
    public static void main(String[] args) {
        if(args.length!=7)throw new IllegalArgumentException("A B thresholdA thresholdB bg sx sy");
        ImagePlus a=open(args[0]),b=open(args[1]);
        if(a.getWidth()!=b.getWidth()||a.getHeight()!=b.getHeight())throw new IllegalArgumentException("Shape mismatch");
        int ta=Integer.parseInt(args[2]),tb=Integer.parseInt(args[3]);
        double bg=Double.parseDouble(args[4]),sx=Double.parseDouble(args[5]),sy=Double.parseDouble(args[6]);
        ImagePlus ma=mask(a,ta),mb=mask(b,tb),mc=new ImageCalculator().run("AND create",ma,mb);
        long n=(long)a.getWidth()*a.getHeight(),x=count(ma),y=count(mb),z=count(mc);
        System.out.println("version="+IJ.getVersion());
        out("n",n);out("a",x);out("b",y);out("c",z);
        out("area_a",x*sx*sy);out("area_b",y*sx*sy);out("area_c",z*sx*sy);
        out("mean_a",mean(a,null));out("positive_mean_a",mean(a,ma));
        out("target_mean_in_a",mean(b,ma)-bg);out("target_integral_in_a",x==0?0:x*(mean(b,ma)-bg));
        out("target_integral_intersection",z==0?0:z*(mean(b,mc)-bg));
        out("particles_a",particles(ma));out("particles_b",particles(mb));
        // Export actual ImageJ masks for exact pixel comparison.
        new FileSaver(ma).saveAsTiff(args[0]+".mask.tif");
        new FileSaver(mb).saveAsTiff(args[1]+".mask.tif");
        new FileSaver(mc).saveAsTiff(args[0]+".intersection.tif");
        BinaryProcessor sk=new BinaryProcessor((ByteProcessor)ma.getProcessor().duplicate());
        sk.skeletonize(255);
        new FileSaver(new ImagePlus("skeleton",sk)).saveAsTiff(args[0]+".skeleton.tif");
    }
}
