"""EC2 decoder test only. Read both archived H.264 streams with the installed
Ubuntu libavformat 57 ABI. Use a current ffmpeg build elsewhere. Export the
luma plane of selected frames for manual checks. No animation is generated.
Run with astra Python -B from research/R. No network or other media inputs.
"""
import ctypes as C
from pathlib import Path
import csv, hashlib, os
from PIL import Image

root = Path("../discussion/methylation-film")
dest = Path("verification/external/iterations/96")/os.getenv("BAP1_FILM_READ","film1")
dest.mkdir(parents=True,exist_ok=False)
fmt = C.CDLL("libavformat.so.57")
vid = C.CDLL("libavcodec.so.57")
util = C.CDLL("libavutil.so.55")
assert fmt.avformat_version() == (57<<16 | 83<<8 | 100)
assert vid.avcodec_version() == (57<<16 | 107<<8 | 100)
P,I = C.c_void_p,C.c_int
def bind(lib, name, out, *args):
    f = getattr(lib,name)
    f.restype = out
    f.argtypes = args
    return f
# Prefixes of the public types shipped with the EC2 FFmpeg 3.4 library.
class Stream(C.Structure):
    _fields_=[("index",I),("id",I),("codec",P)]
class Input(C.Structure):
    _fields_=[("class_",P),("in_fmt",P),("out_fmt",P),("private",P),("io",P),
              ("flags",I),("count",C.c_uint),("streams",C.POINTER(C.POINTER(Stream)))]
class Packet(C.Structure):
    _fields_=[("buf",P),("pts",C.c_int64),("dts",C.c_int64),("data",P),("size",I),("stream",I)]
class Frame(C.Structure):
    _fields_=[("data",P*8),("stride",I*8),("extended",P),("width",I),("height",I),
              ("samples",I),("format",I)]
class Rational(C.Structure):
    _fields_=[("n",I),("d",I)]
fmt.av_register_all()
open_input = bind(fmt,"avformat_open_input",I,C.POINTER(P),C.c_char_p,P,P)
get_info = bind(fmt,"avformat_find_stream_info",I,P,P)
find_stream = bind(fmt,"av_find_best_stream",I,P,I,I,I,C.POINTER(P),I)
read_packet = bind(fmt,"av_read_frame",I,P,P)
rate = bind(fmt,"av_guess_frame_rate",Rational,P,P,P)
open_decoder = bind(vid,"avcodec_open2",I,P,P,P)
send = bind(vid,"avcodec_send_packet",I,P,P)
receive = bind(vid,"avcodec_receive_frame",I,P,P)
allocate_packet = bind(vid,"av_packet_alloc",P)
allocate_frame = bind(util,"av_frame_alloc",P)
unref = bind(vid,"av_packet_unref",None,P)
free_packet = bind(vid,"av_packet_free",None,C.POINTER(P))
free_frame = bind(util,"av_frame_free",None,C.POINTER(P))
close_codec = bind(vid,"avcodec_close",I,P)
close = bind(fmt,"avformat_close_input",None,C.POINTER(P))
set_int = bind(util,"av_opt_set_int",I,P,C.c_char_p,C.c_int64,I)
EOF = -541478725
# One still from each chapter. The last two seconds of a quantitative
# chapter contain the final, fully extended bars and age trajectories.
times=[4,13,22,32,43,54,67,77,87,96,107,119,128,138]
def check(label):
    source=root / ("BAP1-"+label+".mp4")
    with source.open("rb") as f:
        print(source,hashlib.file_digest(f,"sha256").hexdigest())
    ctx, decoder=P(),P()
    assert open_input(C.byref(ctx),os.fsencode(source),None,None)==0
    assert get_info(ctx,None)>=0
    index=find_stream(ctx,0,-1,-1,C.byref(decoder),0)
    assert index>=0 and find_stream(ctx,1,-1,-1,None,0)<0
    info=C.cast(ctx,C.POINTER(Input)).contents
    assert 0 <= index < info.count <= 4
    stream=info.streams[index]
    assert stream.contents.index == index
    codec=stream.contents.codec
    hz=rate(ctx,stream,None)
    assert hz.d>0 and hz.n/hz.d==24
    assert set_int(codec,b"threads",2,0)==0 and open_decoder(codec,decoder,None)==0
    packet=P(allocate_packet())
    frame=P(allocate_frame())
    count=0
    snapshots=[]
    while True:
        status=read_packet(ctx,packet)
        if status<0:
            assert status==EOF
            assert send(codec,None)>=0
        else:
            if C.cast(packet,C.POINTER(Packet)).contents.stream!=index:
                unref(packet)
                continue
            assert send(codec,packet)>=0
            unref(packet)
        while True:
            result=receive(codec,frame)
            if result in (-11,EOF):
                break
            assert result==0
            view=C.cast(frame,C.POINTER(Frame)).contents
            assert 0<view.width<=view.stride[0]<=4096 and 0<view.height<=2160 and view.format==0
            if count in [s*24 for s in times]:
                data=C.string_at(view.data[0],view.stride[0]*view.height)
                im=Image.frombytes("L",(view.width,view.height),data,"raw","L",view.stride[0],1)
                name=f"{label}_{count//24:03}.png"
                im.save(dest/name)
                snapshots.append([label,count,count//24,view.width,view.height,name])
            count+=1
        if status<0:break
    print(label,count,"frames",len(snapshots),"chapter stills",flush=True)
    free_packet(C.byref(packet))
    free_frame(C.byref(frame))
    close_codec(codec)
    close(C.byref(ctx))
    assert count==3408 and len(snapshots)==14
    return snapshots
with (dest/"frames.tsv").open("x") as f:
    writer=csv.writer(f,delimiter="\t",lineterminator="\n")
    writer.writerow(["version","frame_zero","time_seconds","width","height","file"])
    for label in ["presentation","methylation"]:
        writer.writerows(check(label))
        f.flush()
