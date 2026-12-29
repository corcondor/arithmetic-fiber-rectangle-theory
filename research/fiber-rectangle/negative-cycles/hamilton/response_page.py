"""Check the rounded numbers embedded in the offline page."""
import json
from decimal import Decimal, localcontext
from pathlib import Path
from response import second,S


def make_table():
    table = []
    with localcontext() as c:
        c.prec = 72
        for n in range(22):
            row = []
            for L in range(1,25):
                a,b = second(n,L)
                assert a*b>0
                x,y = [format(Decimal(t)/Decimal(S),".8g") for t in (a,b)]
                assert Decimal(x)==Decimal(y)
                row.append(x)
            table.append(row)
    return json.dumps(table,separators=(",",":"))


if __name__=="__main__":
    file = Path(__file__).with_name("20261229-critical-orders.html")
    data = file.read_text(encoding="utf-8").split("const table=",1)[1].split(";",1)[0]
    assert data==make_table()
    print("critical response page, interval checks at eight significant digits",22*24)
