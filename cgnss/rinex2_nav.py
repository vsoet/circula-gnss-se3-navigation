"""Normalize a local GPS-only RINEX 2.11 navigation file to the replay layout.

Input is decompressed ASCII, output RINEX-3-shaped GPS records for the research
reader. Clock/orbit fields, including transmission time, are not imputed.
Metadata and original archive must be retained separately.
"""
import argparse
from pathlib import Path


def convert(source):
    records=iter(source)
    first=next(records)
    if not first[:9].strip().startswith("2.11") or "GPS NAV DATA" not in first[:60]:
        raise ValueError("expected GPS-only RINEX 2.11 navigation data")
    for line in records:
        if line[60:].strip()=="END OF HEADER":break
    else:
        raise ValueError("missing header end")
    yield "     3.03           N: GNSS NAV DATA    G: GPS              RINEX VERSION / TYPE\n"
    yield "                                                            END OF HEADER\n"
    for line in records:
        if not line.strip():continue
        i,y,m,d,h,mi,sec=line[:22].split()
        sec=float(sec)
        prn,yy=int(i),int(y)
        if not 1<=prn<=32 or not sec.is_integer():
            raise ValueError("invalid integer GPS epoch")
        year=2000+yy if yy<80 else 1900+yy
        yield f"G{prn:02d} {year:04d} {int(m):02d} {int(d):02d} {int(h):02d} {int(mi):02d} {int(sec):02d}"+line[22:]
        for _ in range(7):
            row=next(records)
            if not row.startswith("   "):
                raise ValueError("incomplete 8-line GPS record")
            yield " "+row


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("input",type=Path)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    with args.input.open(encoding="ascii") as source:
        data="".join(convert(source))
    with args.output.open("x",encoding="ascii",newline="\n") as out:
        out.write(data)


if __name__=="__main__":main()
