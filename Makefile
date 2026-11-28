GO ?= go
.PHONY: all test displayexp

all: test

test:
	$(GO) vet ./...
	$(GO) test ./...

displayexp:
	$(GO) run ./experiments/displayexp --out experiments/out
