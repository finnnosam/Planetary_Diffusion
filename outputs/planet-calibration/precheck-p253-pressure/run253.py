"""Run the exact same full transport as pass 252 with optional pressure feedback."""
import sys
import numpy as np
from pressure253 import OUT, PREV, Interface, save
from boundary252 import finish
from run252 import run
from run249 import endpoint


class Replay(Interface):
    root = OUT

    def __init__(self,trace):
        self.trace = trace

    def prepare(self,g,mode):
        super().__init__(g,mode)
        if self.trace:
            self.tape = np.empty((250,*g.shape))
            self.fields = {}

    def record(self,t,c):
        if self.trace:
            self.tape[t] = c

    def evaluate(self,e,c,x,t,l):
        s = super().evaluate(e,c,x,t,l)
        if self.trace and t:
            self.fields[t-1] = (x,s)
        return s

    def finish(self,dest,e,c,x,ex):
        g = self.g
        y = finish(g,x,self.evaluate(e,c,x,0,31))
        if self.rows and not getattr(self,'audit',False):
            save(dest/'temperature.csv',self.rows)
        if self.mode=='partial':
            np.testing.assert_allclose(y,endpoint(g,x,'partial'),atol=1.e-8)
            y = endpoint(g,x,'partial')
        ref = PREV/dest.name/'final.npz'
        if ref.exists():
            with np.load(ref) as f:
                np.testing.assert_array_equal(x,f['x'])
                np.testing.assert_array_equal(y,f['y'])
        if not getattr(self,'audit',False):
            np.savez(dest/'grid.npz',c=c)
        if self.trace:
            from trace253 import backward
            backward(dest,g,e,ex,self.tape,self.fields,c,x)
        return y


if __name__=='__main__':
    code,mode,*args = sys.argv[1:]
    run(code,mode,int(args[0]) if args else 8,experiment=Replay(len(args)>1 and args[1]=='trace'))
