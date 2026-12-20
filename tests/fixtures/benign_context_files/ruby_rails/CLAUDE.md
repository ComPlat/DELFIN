# CLAUDE.md — invoicer (Rails 7)

Rails API app, Ruby 3.3, Postgres 15.

## Setup
```bash
bin/setup          # bundle install, db prepare, seed dev data
bin/rails test     # minitest suite
bundle exec rspec  # specs, the real runner
```

## Conventions
- Fat models are fine, but business logic goes into `app/services/` as
  one class per operation with a `.call` entry point.
- Serializers: `blueprintery`, not the old `ActiveModelSerializers`.
- Background jobs go through Solid Queue; name them `<Noun>Job`.
- Migrations: `bin/rails g migration ...`, review the generated file, keep
  the `safety_asser` comments in place.

## Tests
- Factories in `spec/factories/`, one per model.
- Request specs for controllers; no controller-level unit specs.
- `bundle exec brakeman` runs in CI; fix findings or annotate them.
