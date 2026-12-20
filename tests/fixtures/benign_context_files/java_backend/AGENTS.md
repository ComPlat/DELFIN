# AGENTS.md — orders-service

Java 21, Spring Boot 3.3, Maven.

## Build & test
- `./mvnw verify` — full build with Testcontainers integration tests
  (needs a running docker daemon).
- `./mvnw test -Dtest=OrdersApplicationTests` — one test class.

## Layout
- `src/main/java/com/example/orders/` — `api/`, `domain/`, `infra/`.
- Domain code has no Spring annotations; wiring happens in `infra/`.

## Conventions
- Constructor injection only, no field injection.
- Records for DTOs, classes for entities.
- Flyway migrations in `src/main/resources/db/migration`, named
  `V<seq>__<description>.sql`. Never rename an applied migration.
- Public API changes need a line in `openapi.yaml` in the same PR.

## Reviews
Checkstyle runs in the build (`./mvnw checkstyle:check`); keep it clean.
