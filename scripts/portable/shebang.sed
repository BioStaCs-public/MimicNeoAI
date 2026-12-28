1c\
#!/bin/sh\
'''exec' "$(dirname -- "$(readlink -f -- "$0")")/python3" -I -B "$0" "$@"\
' '''
