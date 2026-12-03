import sys,re
def parse(path):
    t=open(path).read(); g=lambda p: (re.search(p,t) or [None,None])[1]
    el=g(r"Elapsed \(wall clock\) time.*?: ([\d:.]+)")
    s=0
    if el:
        for x in el.split(":"): s=s*60+float(x)
    return dict(wall=s, rss_mb=int(g(r"Maximum resident set size \(kbytes\): (\d+)") or 0)/1024, cpu=g(r"Percent of CPU this job got: (\d+)"),
                exit=g(r"Exit status: (\d+)"), timeout=("exit 124" in t), tail=t.strip().splitlines()[-1], timings=g(r"timings: (.*)"), oom=("Killed" in t))
if __name__=="__main__": print(parse(sys.argv[1]))
