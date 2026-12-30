// Scalar evaluation of H(q) at a chosen precision, from the twelfth note.
#define main earlier_lift
#include "../twelfth/root.cpp"
#undef main
int main(int argc,char**argv){
    assert(argc==3);
    int digits=atoi(argv[1]); assert(1<=digits && digits<=1024);
    Z q(argv[2]); assert(q>=0);
    setup(digits);
    std::cerr<<"digits "<<digits<<" setup "<<double(clock())/CLOCKS_PER_SEC<<std::endl;
    Z result=value(q);
    std::cerr<<"digits "<<digits<<" total "<<double(clock())/CLOCKS_PER_SEC<<std::endl;
    std::cout<<digits<<" "<<q<<" "<<result<<std::endl;
    return 0;
}
