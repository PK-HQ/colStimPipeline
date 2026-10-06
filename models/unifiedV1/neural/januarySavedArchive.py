"""Read-only small MATLAB v7.3 structures; native arrays use existing reader."""
import ctypes as ct
import numpy as np
from januaryNativeOptoDecomposition import NativeMat

class Archive(NativeMat):
    def __init__(self,*args):
        super().__init__(*args);hid=ct.c_longlong
        specs={'H5Gopen2':(hid,[hid,ct.c_char_p,hid]),'H5Gget_num_objs':(ct.c_int,[hid,ct.POINTER(ct.c_ulonglong)]),
               'H5Gget_objname_by_idx':(ct.c_longlong,[hid,ct.c_ulonglong,ct.c_void_p,ct.c_size_t]),
               'H5Gclose':(ct.c_int,[hid]),'H5Iget_type':(ct.c_int,[hid]),
               'H5Iget_name':(ct.c_longlong,[hid,ct.c_void_p,ct.c_size_t])}
        for n,(r,a) in specs.items():f=getattr(self.h,n);f.restype=r;f.argtypes=a
    def names(self,path):
        g=self.h.H5Gopen2(self.file,path.encode(),0)
        if g<0:raise ValueError('Missing group '+path)
        try:
            count=ct.c_ulonglong();self.h.H5Gget_num_objs(g,ct.byref(count));out=[]
            for i in range(count.value):
                b=ct.create_string_buffer(1024);self.h.H5Gget_objname_by_idx(g,i,b,1024);out.append(b.value.decode())
            return out
        finally:self.h.H5Gclose(g)
    def ref_path(self,path,index):
        d=self.h.H5Dopen2(self.file,path.encode(),0);typ=self.h.H5Dget_type(d);space=self.h.H5Dget_space(d)
        try:
            dims=(ct.c_ulonglong*self.h.H5Sget_simple_extent_ndims(space))();self.h.H5Sget_simple_extent_dims(space,dims,None)
            w=self.h.H5Tget_size(typ)
            if self.h.H5Tget_class(typ)!=7 or not 0<=index<np.prod(dims):raise ValueError('Bad reference')
            b=ct.create_string_buffer(int(np.prod(dims))*w)
            if self.h.H5Dread(d,typ,0,0,0,b)<0:raise OSError('Reference read failed')
            obj=self.h.H5Rdereference2(self.file,0,0,ct.byref(b,index*w))
            if obj<0:raise OSError('Reference dereference failed')
            try:
                name=ct.create_string_buffer(1024);self.h.H5Iget_name(obj,name,1024)
                return name.value.decode()
            finally:
                (self.h.H5Gclose if self.h.H5Iget_type(obj)==2 else self.h.H5Dclose)(obj)
        finally:self.h.H5Sclose(space);self.h.H5Tclose(typ);self.h.H5Dclose(d)
    def ref(self,path,index):
        return self.read(self.ref_path(path,index))
    def read(self,path):
        self.h.H5Oopen.restype=ct.c_longlong;self.h.H5Oopen.argtypes=[ct.c_longlong,ct.c_char_p,ct.c_longlong]
        self.h.H5Oclose.restype=ct.c_int;self.h.H5Oclose.argtypes=[ct.c_longlong]
        obj=self.h.H5Oopen(self.file,path.encode(),0)
        if obj<0:raise ValueError('Missing object '+path)
        try:
            if self.h.H5Iget_type(obj)==2:return {k:self.read(path+'/'+k) for k in self.names(path)}
            typ=self.h.H5Dget_type(obj);space=self.h.H5Dget_space(obj)
            try:
                if self.h.H5Tget_class(typ)==7:
                    dims=(ct.c_ulonglong*self.h.H5Sget_simple_extent_ndims(space))();self.h.H5Sget_simple_extent_dims(space,dims,None)
                    return [self.ref(path,i) for i in range(int(np.prod(dims)))]
                return self._read(obj)
            finally:self.h.H5Sclose(space);self.h.H5Tclose(typ)
        finally:self.h.H5Oclose(obj)

def chars(a):return ''.join(chr(int(c)) for c in np.asarray(a).ravel(order='F'))
def scalar(a):return float(np.asarray(a).item())
